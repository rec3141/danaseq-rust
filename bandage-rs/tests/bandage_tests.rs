//! Integration and unit tests for `bandage-rs`.

use std::fs::{self, File};
use std::io::Write;
use std::path::PathBuf;
use std::process::Command;

use bandage_rs::gfa::{revcomp, GfaGraph};
use bandage_rs::image::{build_svg_string, ColorMode, ImageConfig};
use bandage_rs::info::{analyze_graph, format_info_json, write_components_tsv};
use bandage_rs::querypaths::{load_fasta, search_queries, QueryConfig, QuerySeq};
use bandage_rs::reduce::{select_subgraph, select_subgraph_checked, write_reduced_gfa, ReduceConfig};

fn temp_dir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("bandage_rs_test_{}_{}", std::process::id(), name));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

/// Deterministic pseudo-random DNA generator (no homopolymer repeats that collide k-mers).
fn make_dna(seed: u64, len: usize) -> Vec<u8> {
    let mut x = seed ^ 0x9e3779b97f4a7c15;
    let bases = [b'A', b'C', b'G', b'T'];
    let mut out = Vec::with_capacity(len);
    for _ in 0..len {
        x = x.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = x;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^= z >> 31;
        out.push(bases[(z & 3) as usize]);
    }
    out
}

#[test]
fn test_gfa_parser_tags_orientations_and_gz() {
    let dir = temp_dir("parser_gz");
    let gfa_path = dir.join("test.gfa");
    let gz_path = dir.join("test.gfa.gz");

    let gfa_text = "\
H\tVN:Z:1.0
S\tn1\tACGTACGTAC\tdp:f:24.5
S\tn2\t*\tLN:i:100\tKC:i:500
S\tn3\tGGGGCCCCAAAA\tdp:i:10\tRC:i:200
S\tn4\tTTTTAAAACCCC\tRC:i:36
L\tn1\t+\tn2\t-\t5M\tRC:i:12
L\tn2\t+\tn1\t-\t5M\tRC:i:12
L\tn2\t-\tn3\t+\t3M1I2M
P\tcontig_1\tn1+,n2-,n3+\t5M,6M
W\tsample1\t0\twalk_1\t0\t120\t>n1<n2>n3
";
    fs::write(&gfa_path, gfa_text).unwrap();

    let gz_bytes = Command::new("gzip")
        .args(["-c", gfa_path.to_str().unwrap()])
        .output()
        .expect("gzip command required for .gz parser test")
        .stdout;
    fs::write(&gz_path, gz_bytes).unwrap();

    for p in [&gfa_path, &gz_path] {
        let g = GfaGraph::from_file(p).unwrap();
        assert_eq!(g.segments.len(), 4);
        assert_eq!(g.segments[0].len, 10);
        assert!((g.segments[0].effective_depth() - 24.5).abs() < 1e-6);
        assert_eq!(g.segments[1].len, 100);
        assert!((g.segments[1].effective_depth() - 5.0).abs() < 1e-6);
        assert!((g.segments[2].effective_depth() - 10.0).abs() < 1e-6);
        assert!((g.segments[3].effective_depth() - 3.0).abs() < 1e-6);
        // Twin link (n2+ -> n1-) deduplicates with (n1+ -> n2-).
        assert_eq!(g.raw_links.len(), 3);
        assert_eq!(g.canonical_edges.len(), 2);
        assert_eq!(g.canonical_edges[0].overlap_bp, 5);
        assert_eq!(g.canonical_edges[1].overlap_bp, 6);
        assert_eq!(g.paths.len(), 1);
        assert_eq!(g.walks.len(), 1);
        assert_eq!(g.resolve_name("contig_1"), vec![0, 1, 2]);
        assert_eq!(g.resolve_name("walk_1"), vec![0, 1, 2]);
    }
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_info_topology_circular_bubble_deadends_and_hub() {
    let dir = temp_dir("info_topo");
    let gfa_path = dir.join("topo.gfa");

    // 1) Single-node circular: c1 (1000 bp, depth 20, overlap 10M)
    // 2) Two-node circular: m1 (500 bp, depth 10) <-> m2 (500 bp, depth 10), overlaps 5M & 5M
    // 3) Simple bubble: b_src (400) -> {b_a (200), b_b (200)} -> b_sink (400), overlaps 0M
    // 4) Repeat hub: f1 (300), f2 (300) -> hub (250, depth 40) -> f3 (300), f4 (300), overlaps 0M
    let mut gfa = String::from("H\tVN:Z:1.0\n");
    let segs = [
        ("c1", 1000, 20.0),
        ("m1", 500, 10.0),
        ("m2", 500, 10.0),
        ("b_src", 400, 20.0),
        ("b_a", 200, 10.0),
        ("b_b", 200, 10.0),
        ("b_sink", 400, 20.0),
        ("f1", 300, 20.0),
        ("f2", 300, 20.0),
        ("hub", 250, 40.0),
        ("f3", 300, 20.0),
        ("f4", 300, 20.0),
    ];
    for (i, &(name, len, dp)) in segs.iter().enumerate() {
        let seq = String::from_utf8(make_dna(100 + i as u64, len)).unwrap();
        gfa.push_str(&format!("S\t{name}\t{seq}\tdp:f:{dp:.1}\n"));
    }
    gfa.push_str(
        "\
L\tc1\t+\tc1\t+\t10M
L\tm1\t+\tm2\t-\t5M
L\tm2\t-\tm1\t+\t5M
L\tb_src\t+\tb_a\t+\t0M
L\tb_src\t+\tb_b\t-\t0M
L\tb_a\t+\tb_sink\t+\t0M
L\tb_b\t-\tb_sink\t+\t0M
L\tf1\t+\thub\t+\t0M
L\tf2\t+\thub\t+\t0M
L\thub\t+\tf3\t+\t0M
L\thub\t+\tf4\t+\t0M
",
    );
    fs::write(&gfa_path, gfa).unwrap();

    let graph = GfaGraph::from_file(&gfa_path).unwrap();
    let info = analyze_graph(&graph, 1);

    assert_eq!(info.node_count, 12);
    assert_eq!(info.edge_count, 11);
    assert_eq!(info.smallest_edge_overlap_bp, 0);
    assert_eq!(info.largest_edge_overlap_bp, 10);
    assert_eq!(info.total_length_bp, 4650);
    assert_eq!(info.total_length_no_overlaps_bp, 4630);
    // Dead ends: c1=0, m1+m2=0, bubble=2 (b_src 5' and b_sink 3'), hub=4 (f1 5', f2 5', f3 3', f4 3') => 6
    assert_eq!(info.dead_ends, 6);
    assert!((info.percentage_dead_ends - 25.0).abs() < 1e-6);
    assert_eq!(info.connected_components, 4);
    assert_eq!(info.largest_component_bp, 1450); // hub component = 4*300 + 250
    assert_eq!(info.single_node_circular, 1);
    assert_eq!(info.multi_node_circular, 1);
    assert_eq!(info.simple_bubbles, 1);
    assert_eq!(info.repeat_hubs, 1);
    assert!((info.median_depth - 20.0).abs() < 1e-6);
    // Estimated length: (1000*20 + 500*10 + 500*10 + 400*20 + 200*10 + 200*10 + 400*20 + 4*300*20 + 250*40) / 20 = 4200
    assert_eq!(info.estimated_sequence_length_bp, 4200);

    let tsv_path = dir.join("components.tsv");
    write_components_tsv(&info, &tsv_path).unwrap();
    let tsv = fs::read_to_string(&tsv_path).unwrap();
    assert_eq!(tsv.lines().count(), 5); // header + 4 components
    let json = format_info_json(&info);
    assert!(json.contains("\"single_node_circular\": 1"));
    assert!(json.contains("\"multi_node_circular\": 1"));
    assert!(json.contains("\"simple_bubbles\": 1"));
    assert!(json.contains("\"repeat_hubs\": 1"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_reduce_1hop_and_2hop_induced_subgraph() {
    let dir = temp_dir("reduce_hops");
    let gfa_path = dir.join("chain.gfa");
    let gfa = "\
H\tVN:Z:1.0
S\tn0\tAAAAAAAAAA\tdp:i:10
S\tn1\tCCCCCCCCCC\tdp:i:10
S\tn2\tGGGGGGGGGG\tdp:i:10
S\tn3\tTTTTTTTTTT\tdp:i:10
S\tn4\tACGTACGTAC\tdp:i:10
S\tside\tTGCATGCATG\tdp:i:10
S\tiso\tATATATATAT\tdp:i:10
L\tn0\t+\tn1\t+\t0M
L\tn1\t+\tn2\t+\t0M
L\tn2\t+\tn3\t+\t0M
L\tn3\t+\tn4\t+\t0M
L\tn2\t+\tside\t-\t0M
P\tp_short\tn1+,n2+,n3+\t0M,0M
P\tp_full\tn0+,n1+,n2+,n3+,n4+\t0M,0M,0M,0M
";
    fs::write(&gfa_path, gfa).unwrap();
    let graph = GfaGraph::from_file(&gfa_path).unwrap();

    // 1-hop around n2 => {n1, n2, n3, side}; p_short preserved, p_full dropped.
    let cfg1 = ReduceConfig {
        scope: "aroundnodes".to_string(),
        seed_names: vec!["n2".to_string()],
        bin_id: None,
        distance: 1,
        min_component_bp: 0,
    };
    let (kept1, seeds1) = select_subgraph(&graph, &cfg1, None);
    let out1 = dir.join("hop1.gfa");
    let fa1 = dir.join("hop1.fa");
    let st1 = write_reduced_gfa(&graph, &kept1, seeds1, &out1, Some(&fa1)).unwrap();
    assert_eq!(st1.kept_nodes, 4);
    assert_eq!(st1.kept_links, 3);
    assert_eq!(st1.kept_paths, 1);
    let g1 = GfaGraph::from_file(&out1).unwrap();
    assert!(g1.seg_index.contains_key("n1"));
    assert!(g1.seg_index.contains_key("n2"));
    assert!(g1.seg_index.contains_key("n3"));
    assert!(g1.seg_index.contains_key("side"));
    assert!(!g1.seg_index.contains_key("n0"));
    assert!(!g1.seg_index.contains_key("iso"));
    let fa_txt = fs::read_to_string(&fa1).unwrap();
    assert_eq!(fa_txt.lines().filter(|l| l.starts_with('>')).count(), 4);

    // 2-hop around n2 => {n0, n1, n2, n3, n4, side}; both paths preserved, iso excluded.
    let cfg2 = ReduceConfig {
        scope: "aroundnodes".to_string(),
        seed_names: vec!["n2".to_string()],
        bin_id: None,
        distance: 2,
        min_component_bp: 0,
    };
    let (kept2, seeds2) = select_subgraph(&graph, &cfg2, None);
    let out2 = dir.join("hop2.gfa");
    let st2 = write_reduced_gfa(&graph, &kept2, seeds2, &out2, None).unwrap();
    assert_eq!(st2.kept_nodes, 6);
    assert_eq!(st2.kept_links, 5);
    assert_eq!(st2.kept_paths, 2);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_reduce_by_bin_via_path_mapping_and_min_component_bp() {
    let dir = temp_dir("reduce_bin");
    let gfa_path = dir.join("bins.gfa");
    let bins_path = dir.join("bins.tsv");

    let s1 = String::from_utf8(make_dna(1, 500)).unwrap();
    let s2 = String::from_utf8(make_dna(2, 500)).unwrap();
    let s3 = String::from_utf8(make_dna(3, 500)).unwrap();
    let s4 = String::from_utf8(make_dna(4, 100)).unwrap();
    let gfa = format!(
        "H\tVN:Z:1.0\nS\tedge_1\t{s1}\tdp:i:15\nS\tedge_2\t{s2}\tdp:i:15\nS\tedge_3\t{s3}\tdp:i:15\nS\tedge_4\t{s4}\tdp:i:5\nL\tedge_1\t+\tedge_2\t+\t0M\nL\tedge_2\t+\tedge_3\t+\t0M\nP\tcontig_10\tedge_1+,edge_2+\t0M\nP\tcontig_small\tedge_4+\t*\n"
    );
    fs::write(&gfa_path, gfa).unwrap();
    fs::write(&bins_path, "contig\tbin\ncontig_10\tbin.20\ncontig_small\tbin.99\n").unwrap();

    let graph = GfaGraph::from_file(&gfa_path).unwrap();
    let bins = graph.load_bins_tsv(&bins_path).unwrap();
    let cfg = ReduceConfig {
        scope: "aroundnodes".to_string(),
        seed_names: Vec::new(),
        bin_id: Some("bin.20".to_string()),
        distance: 1,
        min_component_bp: 0,
    };
    let (kept, seeds) = select_subgraph(&graph, &cfg, Some(&bins));
    assert_eq!(seeds, 2);
    assert!(kept[0] && kept[1] && kept[2] && !kept[3]);

    // Filter full graph by `--min-component-bp 800` drops edge_4 (100 bp) and keeps edge_1..3 (1500 bp).
    let cfg_min = ReduceConfig {
        scope: "all".to_string(),
        seed_names: Vec::new(),
        bin_id: None,
        distance: 0,
        min_component_bp: 800,
    };
    let (kept_min, _) = select_subgraph(&graph, &cfg_min, None);
    assert!(kept_min[0] && kept_min[1] && kept_min[2] && !kept_min[3]);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_querypaths_3node_oriented_path_with_overlaps() {
    let dir = temp_dir("qp_3node");
    let gfa_path = dir.join("split_gene.gfa");

    // Construct a true 600 bp continuous path sequence split across (n1+, n2-, n3+)
    // with GFA overlaps 20M between n1+ -> n2- and 15M between n2- -> n3+.
    let full = make_dna(4242, 700);
    // n1+ covers full[0..260] (260 bp)
    let n1_seq = full[0..260].to_vec();
    // n2- covers full[240..460] (220 bp, overlapping n1+ by 20 bp) -> store reverse complement on S record!
    let n2_minus = full[240..460].to_vec();
    let n2_seq = revcomp(&n2_minus);
    // n3+ covers full[445..700] (255 bp, overlapping n2- by 15 bp)
    let n3_seq = full[445..700].to_vec();
    // Decoy branch from n1+
    let decoy_seq = make_dna(9999, 250);

    let gfa = format!(
        "H\tVN:Z:1.0\nS\tn1\t{}\tdp:f:30.0\nS\tn2\t{}\tdp:f:30.0\nS\tn3\t{}\tdp:f:30.0\nS\tdecoy\t{}\tdp:f:30.0\nL\tn1\t+\tn2\t-\t20M\nL\tn2\t-\tn3\t+\t15M\nL\tn1\t+\tdecoy\t+\t20M\n",
        String::from_utf8(n1_seq).unwrap(),
        String::from_utf8(n2_seq).unwrap(),
        String::from_utf8(n3_seq).unwrap(),
        String::from_utf8(decoy_seq).unwrap(),
    );
    fs::write(&gfa_path, gfa).unwrap();

    // Query gene spans full[100..580] (480 bp crossing both junctions) with 4 SNPs (~99.17% identity).
    let mut query_seq = full[100..580].to_vec();
    for pos in [40, 190, 310, 420] {
        query_seq[pos] = match query_seq[pos] {
            b'A' => b'G',
            b'G' => b'A',
            b'C' => b'T',
            _ => b'C',
        };
    }

    let graph = GfaGraph::from_file(&gfa_path).unwrap();
    let queries = vec![QuerySeq {
        id: "marker_split_3node".to_string(),
        seq: query_seq,
    }];
    let cfg = QueryConfig {
        k: 15,
        window: 3,
        min_identity: 90.0,
        min_coverage: 90.0,
        max_nodes: 6,
        max_paths: 10,
        threads: 1,
    };
    let hits = search_queries(&graph, &queries, &cfg);
    assert!(!hits.is_empty(), "expected multi-node path hit");
    let best = &hits[0];
    assert_eq!(best.path_str, "n1+, n2-, n3+");
    assert!(best.query_cov_pct >= 98.0, "cov={}", best.query_cov_pct);
    assert!(best.identity_pct >= 98.0, "id={}", best.identity_pct);
    assert_eq!(best.mismatches, 4);
    assert_eq!(best.gaps, 0);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_querypaths_single_node_reverse_complement_and_gz() {
    let dir = temp_dir("qp_rc_gz");
    let gfa_path = dir.join("single.gfa");
    let fa_path = dir.join("q.fa");
    let fa_gz_path = dir.join("q.fa.gz");

    let node_seq = make_dna(777, 1200);
    let q_seq = revcomp(&node_seq[200..700]); // 500 bp on minus strand

    fs::write(
        &gfa_path,
        format!(
            "H\tVN:Z:1.0\nS\tcontig_rc\t{}\tdp:i:50\n",
            String::from_utf8(node_seq).unwrap()
        ),
    )
    .unwrap();
    {
        let mut f = File::create(&fa_path).unwrap();
        writeln!(f, ">gene_rc").unwrap();
        writeln!(f, "{}", String::from_utf8(q_seq).unwrap()).unwrap();
    }
    let gz_bytes = Command::new("gzip")
        .args(["-c", fa_path.to_str().unwrap()])
        .output()
        .expect("gzip command required")
        .stdout;
    fs::write(&fa_gz_path, gz_bytes).unwrap();

    let graph = GfaGraph::from_file(&gfa_path).unwrap();
    let queries = load_fasta(&fa_gz_path).unwrap();
    let hits = search_queries(&graph, &queries, &QueryConfig::default());
    assert_eq!(hits.len(), 1);
    assert_eq!(hits[0].path_str, "contig_rc-");
    assert!((hits[0].query_cov_pct - 100.0).abs() < 1e-6);
    assert!((hits[0].identity_pct - 100.0).abs() < 1e-6);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_image_valid_standalone_svg_zero_external_urls_and_ring_geometry() {
    let dir = temp_dir("image_svg");
    let gfa_path = dir.join("viz.gfa");
    let gfa = format!(
        "H\tVN:Z:1.0\nS\tcirc1\t{}\tdp:f:120.0\nS\tm1\t{}\tdp:f:40.0\nS\tm2\t{}\tdp:f:42.0\nS\tb1\t{}\tdp:f:15.0\nS\tb2\t{}\tdp:f:14.0\nL\tcirc1\t+\tcirc1\t+\t0M\nL\tm1\t+\tm2\t+\t0M\nL\tm2\t+\tm1\t+\t0M\nL\tb1\t+\tb2\t-\t0M\n",
        String::from_utf8(make_dna(11, 800)).unwrap(),
        String::from_utf8(make_dna(12, 400)).unwrap(),
        String::from_utf8(make_dna(13, 400)).unwrap(),
        String::from_utf8(make_dna(14, 300)).unwrap(),
        String::from_utf8(make_dna(15, 300)).unwrap(),
    );
    fs::write(&gfa_path, gfa).unwrap();

    let graph = GfaGraph::from_file(&gfa_path).unwrap();
    let info = analyze_graph(&graph, 1);

    for mode in [
        ColorMode::Depth,
        ColorMode::Gc,
        ColorMode::Bin,
        ColorMode::Component,
        ColorMode::Circular,
    ] {
        let cfg = ImageConfig {
            width: 1200,
            height: 800,
            color: mode,
            labels: true,
            max_nodes: 500,
            min_component_bp: 0,
            title: "Test Graph <A&B>".to_string(),
            threads: 1,
        };
        let (svg, stats) = build_svg_string(&graph, &info, None, &cfg);
        assert_eq!(stats.rendered_nodes, 5);
        assert_eq!(stats.circular_rings, 1);
        assert!(svg.starts_with("<?xml version=\"1.0\" encoding=\"UTF-8\"?>"));
        assert!(svg.contains("<svg xmlns=\"http://www.w3.org/2000/svg\""));
        assert!(svg.trim_end().ends_with("</svg>"));
        // Verify circular ring geometry, smooth cubic Bezier edges, hover titles, and XML escaping.
        assert!(svg.contains("<circle class=\"node-ribbon\""));
        assert!(svg.contains("<path class=\"edge\""));
        assert!(svg.contains("<title>Node: circ1"));
        assert!(svg.contains("Test Graph &lt;A&amp;B&gt;"));
        // Zero external URLs or asset references.
        assert!(!svg.contains("href="));
        assert!(!svg.contains("xlink:href"));
        assert!(!svg.contains("@import"));
        assert!(!svg.contains("url(http"));
        assert!(!svg.contains("https://"));
        // Only http:// allowed is the mandatory W3C SVG namespace URI.
        let without_ns = svg.replace("http://www.w3.org/2000/svg", "");
        assert!(!without_ns.contains("http://"));
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_determinism_threads_1_vs_2() {
    let dir = temp_dir("determinism");
    let gfa_path = dir.join("multi.gfa");
    let mut gfa = String::from("H\tVN:Z:1.0\n");
    let mut queries = Vec::new();
    for i in 0..48usize {
        let seq = make_dna(1000 + i as u64, 400 + (i % 7) * 50);
        if i < 6 {
            queries.push(QuerySeq {
                id: format!("q_{i}"),
                seq: seq[50..320].to_vec(),
            });
        }
        gfa.push_str(&format!(
            "S\tnode_{i}\t{}\tdp:f:{:.1}\n",
            String::from_utf8(seq).unwrap(),
            5.0 + (i as f64) * 1.5
        ));
        if i % 3 == 0 {
            gfa.push_str(&format!("L\tnode_{i}\t+\tnode_{i}\t+\t0M\n"));
        } else if i % 3 == 2 {
            gfa.push_str(&format!("L\tnode_{}\t+\tnode_{i}\t+\t0M\n", i - 1));
        }
    }
    fs::write(&gfa_path, gfa).unwrap();
    let graph = GfaGraph::from_file(&gfa_path).unwrap();

    // 1) info JSON determinism
    let info1 = analyze_graph(&graph, 1);
    let info2 = analyze_graph(&graph, 2);
    assert_eq!(format_info_json(&info1), format_info_json(&info2));

    // 2) querypaths determinism
    let mut qcfg1 = QueryConfig::default();
    qcfg1.threads = 1;
    let mut qcfg2 = QueryConfig::default();
    qcfg2.threads = 2;
    let h1 = search_queries(&graph, &queries, &qcfg1);
    let h2 = search_queries(&graph, &queries, &qcfg2);
    assert_eq!(h1.len(), h2.len());
    for (a, b) in h1.iter().zip(h2.iter()) {
        assert_eq!(a.query_id, b.query_id);
        assert_eq!(a.path_str, b.path_str);
        assert_eq!(a.score, b.score);
        assert_eq!(a.node_start, b.node_start);
        assert_eq!(a.node_end, b.node_end);
    }

    // 3) image SVG determinism
    let mut icfg1 = ImageConfig::default();
    icfg1.threads = 1;
    let mut icfg2 = ImageConfig::default();
    icfg2.threads = 2;
    let (svg1, _) = build_svg_string(&graph, &info1, None, &icfg1);
    let (svg2, _) = build_svg_string(&graph, &info2, None, &icfg2);
    assert_eq!(svg1, svg2);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_cli_end_to_end_subcommands() {
    let dir = temp_dir("cli_e2e");
    let gfa_path = dir.join("e2e.gfa");
    let q_path = dir.join("q.fa");
    let red_path = dir.join("red.gfa");
    let svg_path = dir.join("graph.svg");
    let comp_tsv = dir.join("components.tsv");
    let qp_tsv = dir.join("qp.tsv");

    let s1 = make_dna(501, 400);
    let s2 = make_dna(502, 400);
    fs::write(
        &gfa_path,
        format!(
            "H\tVN:Z:1.0\nS\ta\t{}\tdp:i:25\nS\tb\t{}\tdp:i:25\nL\ta\t+\tb\t+\t0M\n",
            String::from_utf8(s1.clone()).unwrap(),
            String::from_utf8(s2.clone()).unwrap()
        ),
    )
    .unwrap();
    let mut joined = s1[250..].to_vec();
    joined.extend_from_slice(&s2[..150]);
    fs::write(
        &q_path,
        format!(">junc_gene\n{}\n", String::from_utf8(joined).unwrap()),
    )
    .unwrap();

    let bin = env!("CARGO_BIN_EXE_bandage-rs");

    let st_info = Command::new(bin)
        .args([
            "info",
            gfa_path.to_str().unwrap(),
            "--json",
            "--components-tsv",
            comp_tsv.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(st_info.status.success());
    assert!(String::from_utf8_lossy(&st_info.stdout).contains("\"node_count\": 2"));
    assert!(comp_tsv.exists());

    let st_red = Command::new(bin)
        .args([
            "reduce",
            gfa_path.to_str().unwrap(),
            red_path.to_str().unwrap(),
            "--scope",
            "aroundnodes",
            "--nodes",
            "a",
            "--distance",
            "1",
        ])
        .output()
        .unwrap();
    assert!(st_red.status.success());
    assert!(red_path.exists());

    let st_qp = Command::new(bin)
        .args([
            "querypaths",
            gfa_path.to_str().unwrap(),
            "-q",
            q_path.to_str().unwrap(),
            "-o",
            qp_tsv.to_str().unwrap(),
            "--threads",
            "2",
        ])
        .output()
        .unwrap();
    assert!(st_qp.status.success());
    let qp_out = fs::read_to_string(&qp_tsv).unwrap();
    assert!(qp_out.contains("a+, b+"));

    let st_img = Command::new(bin)
        .args([
            "image",
            gfa_path.to_str().unwrap(),
            "--out",
            svg_path.to_str().unwrap(),
            "--color",
            "circular",
            "--labels",
        ])
        .output()
        .unwrap();
    assert!(st_img.status.success());
    let svg_txt = fs::read_to_string(&svg_path).unwrap();
    assert!(svg_txt.contains("</svg>"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_image_truncated_multi_node_cycle_does_not_panic() {
    let dir = temp_dir("image_trunc_cycle");
    let gfa_path = dir.join("cycle10.gfa");
    let mut gfa = String::from("H\tVN:Z:1.0\n");
    for i in 0..10usize {
        // Varying lengths ensure non-contiguous longest-segment selection when truncated.
        let len = if i % 2 == 0 { 600 + i * 20 } else { 200 + i * 10 };
        let seq = String::from_utf8(make_dna(700 + i as u64, len)).unwrap();
        gfa.push_str(&format!("S\tn{i}\t{seq}\tdp:f:30.0\n"));
    }
    for i in 0..10usize {
        gfa.push_str(&format!("L\tn{i}\t+\tn{}\t+\t0M\n", (i + 1) % 10));
    }
    fs::write(&gfa_path, gfa).unwrap();

    let graph = GfaGraph::from_file(&gfa_path).unwrap();
    let info = analyze_graph(&graph, 1);
    assert_eq!(info.multi_node_circular, 1);

    for max_nodes in [1usize, 3, 5, 9, 10] {
        let cfg = ImageConfig {
            width: 800,
            height: 600,
            color: ColorMode::Circular,
            labels: true,
            max_nodes,
            min_component_bp: 0,
            title: format!("Cycle cap {max_nodes}"),
            threads: 1,
        };
        let (svg, stats) = build_svg_string(&graph, &info, None, &cfg);
        assert_eq!(stats.rendered_nodes, max_nodes);
        assert!(svg.starts_with("<?xml version=\"1.0\" encoding=\"UTF-8\"?>"));
        assert!(svg.trim_end().ends_with("</svg>"));
    }

    // Verify CLI invocation with `--max-nodes 5`.
    let bin = env!("CARGO_BIN_EXE_bandage-rs");
    let svg_out = dir.join("c10_5.svg");
    let out = Command::new(bin)
        .args([
            "image",
            gfa_path.to_str().unwrap(),
            "-o",
            svg_out.to_str().unwrap(),
            "--max-nodes",
            "5",
        ])
        .output()
        .unwrap();
    assert!(out.status.success(), "stderr={}", String::from_utf8_lossy(&out.stderr));
    assert!(svg_out.exists());

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_reduce_rejects_unresolved_nodes_and_bin_id() {
    let dir = temp_dir("reduce_unresolved");
    let gfa_path = dir.join("small.gfa");
    let bins_path = dir.join("bins.tsv");
    fs::write(
        &gfa_path,
        "H\tVN:Z:1.0\nS\tn0\tACGTACGTAC\nS\tn1\tTGCATGCATG\nL\tn0\t+\tn1\t+\t0M\n",
    )
    .unwrap();
    fs::write(&bins_path, "contig\tbin\nn0\tbinA\n").unwrap();

    let graph = GfaGraph::from_file(&gfa_path).unwrap();
    let bins = graph.load_bins_tsv(&bins_path).unwrap();

    // Library API: select_subgraph does not fall back to keep-all on unresolved seeds.
    let cfg_typo = ReduceConfig {
        scope: String::new(),
        seed_names: vec!["n_typo".to_string()],
        bin_id: None,
        distance: 1,
        min_component_bp: 0,
    };
    let (kept_typo, seeds_typo) = select_subgraph(&graph, &cfg_typo, None);
    assert_eq!(seeds_typo, 0);
    assert!(kept_typo.iter().all(|&k| !k));
    assert!(select_subgraph_checked(&graph, &cfg_typo, None).is_err());

    let cfg_bin = ReduceConfig {
        scope: String::new(),
        seed_names: Vec::new(),
        bin_id: Some("binZ".to_string()),
        distance: 1,
        min_component_bp: 0,
    };
    assert!(select_subgraph_checked(&graph, &cfg_bin, Some(&bins)).is_err());

    // CLI invocations must exit non-zero and not write output files.
    let bin = env!("CARGO_BIN_EXE_bandage-rs");
    for (tag, extra) in [
        ("typo", vec!["--nodes", "n_typo", "--distance", "1"]),
        (
            "binZ",
            vec!["--bins", bins_path.to_str().unwrap(), "--bin-id", "binZ"],
        ),
        (
            "around_typo",
            vec!["--scope", "aroundnodes", "--nodes", "n_typo"],
        ),
    ] {
        let out_gfa = dir.join(format!("out_{tag}.gfa"));
        let mut cmd = Command::new(bin);
        cmd.arg("reduce")
            .arg(gfa_path.to_str().unwrap())
            .arg(out_gfa.to_str().unwrap());
        for a in extra {
            cmd.arg(a);
        }
        let res = cmd.output().unwrap();
        assert!(!res.status.success(), "case={tag} unexpectedly succeeded");
        assert!(!out_gfa.exists(), "case={tag} wrote output on error");
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_duplicate_segments_rejected_and_softmask_case_preserved() {
    let dir = temp_dir("dup_and_case");

    // 1) Duplicate S lines must be rejected instead of double-counted.
    let dup_path = dir.join("dup.gfa");
    fs::write(
        &dup_path,
        "H\tVN:Z:1.0\nS\ta\tACGTACGTAC\nS\ta\tTTTTTTTTTTTTTTTT\n",
    )
    .unwrap();
    let err = GfaGraph::from_file(&dup_path).unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);
    assert!(err.to_string().contains("duplicate"));

    // 2) Soft-masked lowercase bases are preserved by reduce and matched by querypaths.
    let lower_path = dir.join("lower.gfa");
    let seq_upper = make_dna(9001, 200);
    let mut seq_mixed = seq_upper.clone();
    for b in &mut seq_mixed[20..120] {
        *b = b.to_ascii_lowercase();
    }
    let mixed_str = String::from_utf8(seq_mixed.clone()).unwrap();
    fs::write(&lower_path, format!("H\tVN:Z:1.0\nS\tm\t{mixed_str}\n")).unwrap();

    let graph = GfaGraph::from_file(&lower_path).unwrap();
    assert_eq!(graph.segments[0].seq, seq_mixed);

    let red_path = dir.join("lower_red.gfa");
    let cfg = ReduceConfig {
        scope: "aroundnodes".to_string(),
        seed_names: vec!["m".to_string()],
        bin_id: None,
        distance: 0,
        min_component_bp: 0,
    };
    let (kept, seeds) = select_subgraph_checked(&graph, &cfg, None).unwrap();
    write_reduced_gfa(&graph, &kept, seeds, &red_path, None).unwrap();
    let red_txt = fs::read_to_string(&red_path).unwrap();
    assert!(red_txt.contains(&format!("S\tm\t{mixed_str}")));

    // Uppercase query matches soft-masked segment at 100% identity.
    let hits = search_queries(
        &graph,
        &[QuerySeq {
            id: "q_soft".to_string(),
            seq: seq_upper,
        }],
        &QueryConfig::default(),
    );
    assert_eq!(hits.len(), 1);
    assert!((hits[0].identity_pct - 100.0).abs() < 1e-6);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_reduce_rejects_overlapping_gfa_and_fasta_outputs() {
    let dir = temp_dir("reduce_overlap_out");
    let gfa_path = dir.join("cycle.gfa");
    fs::write(
        &gfa_path,
        "H\tVN:Z:1.0\nS\tn0\tACGTACGT\nL\tn0\t+\tn0\t+\t0M\n",
    )
    .unwrap();
    let graph = GfaGraph::from_file(&gfa_path).unwrap();

    let collision = dir.join("collision.gfa");
    let alias = dir.join(".").join("collision.gfa");
    let kept = vec![true];

    let lib_res = write_reduced_gfa(&graph, &kept, 1, &collision, Some(&alias));
    assert!(lib_res.is_err(), "library write_reduced_gfa must reject overlapping outputs");
    assert!(
        !collision.exists(),
        "overlapping outputs must be rejected before creating files"
    );

    let bin = env!("CARGO_BIN_EXE_bandage-rs");
    let cli_res = Command::new(bin)
        .args([
            "reduce",
            gfa_path.to_str().unwrap(),
            collision.to_str().unwrap(),
            "--fasta",
            collision.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(!cli_res.status.success(), "CLI reduce must reject overlapping outputs");
    assert!(!collision.exists(), "CLI must not create file on overlapping outputs");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_ambiguous_walk_names_and_unresolved_walk_rejection() {
    let dir = temp_dir("walk_ambiguity_and_unresolved");
    let rep_ab = dir.join("repeated_ab.gfa");
    let rep_ba = dir.join("repeated_ba.gfa");
    fs::write(
        &rep_ab,
        concat!(
            "H\tVN:Z:1.1\n",
            "S\ta\tACGT\n",
            "S\tb\tTGCA\n",
            "W\talpha\t0\tx\t*\t*\t>a\n",
            "W\tbeta\t0\tx\t*\t*\t>b\n",
        ),
    )
    .unwrap();
    fs::write(
        &rep_ba,
        concat!(
            "H\tVN:Z:1.1\n",
            "S\ta\tACGT\n",
            "S\tb\tTGCA\n",
            "W\tbeta\t0\tx\t*\t*\t>b\n",
            "W\talpha\t0\tx\t*\t*\t>a\n",
        ),
    )
    .unwrap();

    for path in [&rep_ab, &rep_ba] {
        let g = GfaGraph::from_file(path).unwrap();
        assert!(g.is_ambiguous_name("x"));
        assert!(g.resolve_name("x").is_empty());
        assert_eq!(g.resolve_name("alpha#0#x"), vec![g.seg_index["a"]]);
        assert_eq!(g.resolve_name("beta#0#x"), vec![g.seg_index["b"]]);

        let cfg_amb = ReduceConfig {
            scope: String::new(),
            seed_names: vec!["x".to_string()],
            bin_id: None,
            distance: 0,
            min_component_bp: 0,
        };
        let err = select_subgraph_checked(&g, &cfg_amb, None).unwrap_err();
        assert!(
            err.contains("ambiguous"),
            "expected ambiguous walk error, got: {err}"
        );

        let cfg_qual = ReduceConfig {
            scope: String::new(),
            seed_names: vec!["alpha#0#x".to_string()],
            bin_id: None,
            distance: 0,
            min_component_bp: 0,
        };
        let (kept, seeds) = select_subgraph_checked(&g, &cfg_qual, None).unwrap();
        assert_eq!(seeds, 1);
        assert!(kept[g.seg_index["a"]]);
        assert!(!kept[g.seg_index["b"]]);
    }

    // Walk containing an absent segment must be rejected as a whole and never emitted.
    let invalid_path = dir.join("invalid_walk.gfa");
    fs::write(
        &invalid_path,
        "H\tVN:Z:1.1\nS\ta\tACGT\nW\talpha\t0\tx\t*\t*\t>a>missing\n",
    )
    .unwrap();
    let g_inv = GfaGraph::from_file(&invalid_path).unwrap();
    assert!(g_inv.walks.is_empty());
    assert!(g_inv.resolve_name("x").is_empty());

    let bin = env!("CARGO_BIN_EXE_bandage-rs");
    let invalid_out = dir.join("invalid_out.gfa");
    let res = Command::new(bin)
        .args([
            "reduce",
            invalid_path.to_str().unwrap(),
            invalid_out.to_str().unwrap(),
            "--nodes",
            "x",
            "--distance",
            "0",
        ])
        .output()
        .unwrap();
    assert!(!res.status.success(), "unresolved walk seed must fail");
    assert!(!invalid_out.exists());

    // Reducing around valid segment `a` must not emit the dangling walk `>a>missing`.
    let clean_out = dir.join("clean_out.gfa");
    let res2 = Command::new(bin)
        .args([
            "reduce",
            invalid_path.to_str().unwrap(),
            clean_out.to_str().unwrap(),
            "--nodes",
            "a",
            "--distance",
            "0",
        ])
        .output()
        .unwrap();
    assert!(res2.status.success());
    let emitted = fs::read_to_string(&clean_out).unwrap();
    assert!(!emitted.contains("missing"), "dangling walk leaked:\n{emitted}");

    let _ = fs::remove_dir_all(&dir);
}
