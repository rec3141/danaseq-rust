//! Drop-in `bin/` symlink and POSIX shim generator so danaSeq Nextflow processes
//! and interactive shells invoke verified pure-Rust binaries directly via `$PATH`.

use crate::doctor::discover_binaries;
use crate::registry::TOOL_REGISTRY;
use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::os::unix::fs::{symlink, MetadataExt, PermissionsExt};
use std::path::{Component, Path, PathBuf};

#[derive(Debug, Clone)]
pub struct InstalledShim {
    pub name: String,
    pub kind: &'static str,
    pub target_crate: String,
    pub target_bin: PathBuf,
}

#[derive(Debug, Clone)]
pub struct ShimReport {
    pub installed: Vec<InstalledShim>,
    pub skipped: Vec<(String, String)>,
}

#[derive(Debug, Clone, Copy)]
enum ShimKind {
    Symlink,
    Subcommand(&'static str),
    DefaultSubcommand(&'static str, &'static [&'static str]),
    Gtdbtk,
    Tadpole,
    Prodigal,
    Barrnap,
    Filtlong,
}

pub struct ShimSpec {
    pub shim_name: &'static str,
    pub crate_name: &'static str,
    kind: ShimKind,
}

pub const DROPIN_SHIMS: &[ShimSpec] = &[
    // BBTools multi-call `.sh` and read-hygiene shims
    ShimSpec { shim_name: "bbduk.sh", crate_name: "bbduk-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "clumpify.sh", crate_name: "bbduk-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "filterbytile.sh", crate_name: "bbduk-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "bbmerge.sh", crate_name: "bbduk-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "bbmerge-auto.sh", crate_name: "bbduk-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "bbmap.sh", crate_name: "bbmap-rs", kind: ShimKind::Subcommand("map") },
    ShimSpec { shim_name: "removehuman.sh", crate_name: "bbmap-rs", kind: ShimKind::Subcommand("dehost") },
    ShimSpec { shim_name: "bbnorm.sh", crate_name: "bbnorm-rs", kind: ShimKind::Subcommand("norm") },
    ShimSpec { shim_name: "tadpole.sh", crate_name: "bbnorm-rs", kind: ShimKind::Tadpole },
    ShimSpec { shim_name: "dedupe.sh", crate_name: "dedupe-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "reformat.sh", crate_name: "dedupe-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "statswrapper.sh", crate_name: "dedupe-rs", kind: ShimKind::Symlink },
    ShimSpec {
        shim_name: "sendsketch.sh",
        crate_name: "sketch-rs",
        kind: ShimKind::DefaultSubcommand("classify", &["build", "classify", "dist", "info"]),
    },
    ShimSpec {
        shim_name: "comparesketch.sh",
        crate_name: "sketch-rs",
        kind: ShimKind::DefaultSubcommand("dist", &["build", "classify", "dist", "info"]),
    },
    ShimSpec { shim_name: "bbsplit.sh", crate_name: "bbsplit-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "seal.sh", crate_name: "bbsplit-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "bloomfilter.sh", crate_name: "bbsplit-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "kmercountexact.sh", crate_name: "bbkmer-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "khist.sh", crate_name: "bbkmer-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "bbcountunique.sh", crate_name: "bbkmer-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "loglog.sh", crate_name: "bbkmer-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "randomreads.sh", crate_name: "bbkmer-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "mutate.sh", crate_name: "bbkmer-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "shred.sh", crate_name: "bbkmer-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "pileup.sh", crate_name: "bbvar-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "callvariants.sh", crate_name: "bbvar-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "bbcms.sh", crate_name: "bbvar-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "bbmask.sh", crate_name: "bbmask-repair-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "repair.sh", crate_name: "bbmask-repair-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "filterbyname.sh", crate_name: "bbmask-repair-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "demuxbyname.sh", crate_name: "bbmask-repair-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "poretrim", crate_name: "bbmask-repair-rs", kind: ShimKind::Symlink },
    ShimSpec {
        shim_name: "quickclade.sh",
        crate_name: "quickclade-rs",
        kind: ShimKind::DefaultSubcommand("classify", &["build", "classify", "inspect"]),
    },
    // Major bioinformatics drop-in shims
    ShimSpec { shim_name: "samtools", crate_name: "samtools-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "bedtools", crate_name: "bedtools-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "bcftools", crate_name: "bcftools-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "seqkit", crate_name: "seqkit-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "skani", crate_name: "skani-coverm-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "coverm", crate_name: "skani-coverm-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "quast", crate_name: "quast-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "metaquast", crate_name: "quast-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "bandage", crate_name: "bandage-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "fastqc", crate_name: "fastqc-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "multiqc", crate_name: "multiqc-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "filtlong", crate_name: "filtlong-rs", kind: ShimKind::Filtlong },
    ShimSpec { shim_name: "minimap2", crate_name: "lr-map-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "strobealign", crate_name: "strobe-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "prodigal", crate_name: "orfcall-rs", kind: ShimKind::Prodigal },
    ShimSpec { shim_name: "hmmsearch", crate_name: "hmmscan-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "diamond", crate_name: "protalign-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "checkm2", crate_name: "checkm2-rs", kind: ShimKind::Symlink },
    ShimSpec {
        shim_name: "busco",
        crate_name: "busco-euk-rs",
        kind: ShimKind::DefaultSubcommand("assess", &["assess", "build-odb", "info"]),
    },
    ShimSpec { shim_name: "metabat2", crate_name: "metabat-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "maxbin2", crate_name: "maxbin-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "semibin2", crate_name: "semibin-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "vamb", crate_name: "vamb-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "binette", crate_name: "binette-rs", kind: ShimKind::Symlink },
    ShimSpec {
        shim_name: "magscot",
        crate_name: "magscot-rs",
        kind: ShimKind::DefaultSubcommand("consensus", &["consensus", "derep"]),
    },
    ShimSpec {
        shim_name: "galah",
        crate_name: "magscot-rs",
        kind: ShimKind::DefaultSubcommand("derep", &["consensus", "derep"]),
    },
    ShimSpec {
        shim_name: "kraken2",
        crate_name: "taxkmer-rs",
        kind: ShimKind::DefaultSubcommand("classify", &["build", "classify", "report-diff", "inspect"]),
    },
    ShimSpec {
        shim_name: "kaiju",
        crate_name: "taxkmer-rs",
        kind: ShimKind::DefaultSubcommand("classify", &["build", "classify", "report-diff", "inspect"]),
    },
    ShimSpec { shim_name: "gtdbtk", crate_name: "gtdb-place-rs", kind: ShimKind::Gtdbtk },
    ShimSpec { shim_name: "mafft", crate_name: "msa-rs", kind: ShimKind::Symlink },
    ShimSpec {
        shim_name: "featureCounts",
        crate_name: "featcount-rs",
        kind: ShimKind::DefaultSubcommand("count", &["count", "gene-depths"]),
    },
    ShimSpec { shim_name: "salmon", crate_name: "salmon-rs", kind: ShimKind::Symlink },
    ShimSpec { shim_name: "mmseqs", crate_name: "linclust-rs", kind: ShimKind::Symlink },
    ShimSpec {
        shim_name: "roary",
        crate_name: "pangenome-rs",
        kind: ShimKind::DefaultSubcommand("build", &["build"]),
    },
    ShimSpec {
        shim_name: "sortmerna",
        crate_name: "rrna-sort-rs",
        kind: ShimKind::DefaultSubcommand("filter", &["index", "filter", "scan", "info"]),
    },
    ShimSpec { shim_name: "barrnap", crate_name: "rrna-sort-rs", kind: ShimKind::Barrnap },
    ShimSpec { shim_name: "tiara", crate_name: "eukscreen-rs", kind: ShimKind::Symlink },
    ShimSpec {
        shim_name: "genomad",
        crate_name: "mge-scan-rs",
        kind: ShimKind::DefaultSubcommand("classify", &["classify", "islands", "integrons"]),
    },
    ShimSpec {
        shim_name: "amrfinder",
        crate_name: "amr-scan-rs",
        kind: ShimKind::DefaultSubcommand("amr", &["amr", "cazy"]),
    },
    ShimSpec { shim_name: "bakta", crate_name: "bakta-annot-rs", kind: ShimKind::Symlink },
    ShimSpec {
        shim_name: "jgi_summarize_bam_contig_depths",
        crate_name: "covdepth-rs",
        kind: ShimKind::Symlink,
    },
];

fn shell_quote(path: &Path) -> String {
    let s = path.display().to_string();
    format!("'{}'", s.replace('\'', "'\\''"))
}

fn normalize_lexical(path: &Path) -> PathBuf {
    let mut out = PathBuf::new();
    for comp in path.components() {
        match comp {
            Component::CurDir => {}
            Component::ParentDir => {
                if !out.pop() {
                    out.push(comp.as_os_str());
                }
            }
            other => out.push(other.as_os_str()),
        }
    }
    out
}

/// Resolves `path` by canonicalizing its deepest existing ancestor and appending remaining
/// lexical components. Follows symlinks along all existing components including the leaf.
fn resolve_path_follow(path: &Path) -> PathBuf {
    let abs = if path.is_absolute() {
        path.to_path_buf()
    } else if let Ok(cwd) = std::env::current_dir() {
        cwd.join(path)
    } else {
        path.to_path_buf()
    };
    if let Ok(canon) = fs::canonicalize(&abs) {
        return canon;
    }
    let norm = normalize_lexical(&abs);
    let mut cur = norm.as_path();
    let mut tail = Vec::new();
    while !cur.exists() {
        if let Some(name) = cur.file_name() {
            tail.push(name.to_os_string());
        }
        match cur.parent() {
            Some(parent) if parent != cur => cur = parent,
            _ => break,
        }
    }
    let mut base = fs::canonicalize(cur).unwrap_or_else(|_| cur.to_path_buf());
    for seg in tail.into_iter().rev() {
        base.push(seg);
    }
    normalize_lexical(&base)
}

/// Resolves the directory entry location of `path` by canonicalizing its parent directory
/// without following a symlink at the final component.
fn canonical_entry_path(path: &Path) -> PathBuf {
    let abs = if path.is_absolute() {
        path.to_path_buf()
    } else if let Ok(cwd) = std::env::current_dir() {
        cwd.join(path)
    } else {
        path.to_path_buf()
    };
    match (abs.parent(), abs.file_name()) {
        (Some(parent), Some(name)) => resolve_path_follow(parent).join(name),
        _ => resolve_path_follow(&abs),
    }
}

fn file_dev_ino(path: &Path) -> Option<(u64, u64)> {
    fs::metadata(path).ok().map(|m| (m.dev(), m.ino()))
}

fn ensure_safe_replace(dest: &Path, target: &Path) -> Result<(), String> {
    let dest_entry = canonical_entry_path(dest);
    let target_resolved = resolve_path_follow(target);
    if dest_entry == target_resolved {
        return Err(format!(
            "refusing to overwrite source executable {} at {}",
            target_resolved.display(),
            dest.display()
        ));
    }
    if let Ok(lmeta) = fs::symlink_metadata(dest) {
        if !lmeta.file_type().is_symlink() {
            if lmeta.is_dir() {
                return Err(format!(
                    "refusing to replace directory {} with shim/symlink",
                    dest.display()
                ));
            }
            if let Some(target_id) = file_dev_ino(&target_resolved) {
                if (lmeta.dev(), lmeta.ino()) == target_id {
                    return Err(format!(
                        "refusing to replace source executable / hard link {} (same file as {})",
                        dest.display(),
                        target_resolved.display()
                    ));
                }
            }
        }
    }
    Ok(())
}

fn write_posix_shim(path: &Path, target: &Path, body: &str) -> Result<(), String> {
    ensure_safe_replace(path, target)?;
    if path.exists() || path.symlink_metadata().is_ok() {
        fs::remove_file(path)
            .map_err(|e| format!("failed to replace {}: {}", path.display(), e))?;
    }
    fs::write(path, body).map_err(|e| format!("failed to write {}: {}", path.display(), e))?;
    fs::set_permissions(path, fs::Permissions::from_mode(0o755))
        .map_err(|e| format!("failed to chmod {}: {}", path.display(), e))?;
    Ok(())
}

fn create_symlink_replace(target: &Path, link_path: &Path) -> Result<(), String> {
    ensure_safe_replace(link_path, target)?;
    if link_path.exists() || link_path.symlink_metadata().is_ok() {
        fs::remove_file(link_path)
            .map_err(|e| format!("failed to replace {}: {}", link_path.display(), e))?;
    }
    symlink(target, link_path)
        .map_err(|e| format!("failed to symlink {} -> {}: {}", link_path.display(), target.display(), e))?;
    Ok(())
}

fn render_shim_script(kind: &ShimKind, target: &Path) -> String {
    let q = shell_quote(target);
    match kind {
        ShimKind::Symlink => unreachable!(),
        ShimKind::Subcommand(sub) => format!(
            "#!/bin/sh\n# Auto-generated by danaseq-rs install-shims\nexec {} {} \"$@\"\n",
            q, sub
        ),
        ShimKind::DefaultSubcommand(default_sub, passthrough) => {
            let pat = passthrough.join("|");
            format!(
                "#!/bin/sh\n# Auto-generated by danaseq-rs install-shims (default subcommand: {})\n\
                 case \"$1\" in\n\
                   \"\"|{}|-h|--help|help|-V|--version)\n\
                     exec {} \"$@\"\n\
                     ;;\n\
                   *)\n\
                     exec {} {} \"$@\"\n\
                     ;;\n\
                 esac\n",
                default_sub, pat, q, q, default_sub
            )
        }
        ShimKind::Gtdbtk => format!(
            "#!/bin/sh\n# Auto-generated by danaseq-rs install-shims (gtdbtk -> gtdb-place-rs)\n\
             case \"$1\" in\n\
               classify_wf)\n\
                 shift\n\
                 exec {} classify \"$@\"\n\
                 ;;\n\
               \"\"|build|classify|inspect|-h|--help|help|-V|--version)\n\
                 exec {} \"$@\"\n\
                 ;;\n\
               *)\n\
                 exec {} classify \"$@\"\n\
                 ;;\n\
             esac\n",
            q, q, q
        ),
        ShimKind::Tadpole => format!(
            "#!/bin/sh\n# Auto-generated by danaseq-rs install-shims (tadpole.sh -> bbnorm-rs)\n\
             mode=assemble\n\
             for arg in \"$@\"; do\n\
               case \"$arg\" in\n\
                 mode=correct|mode=ecc) mode=correct ;;\n\
                 mode=contig|mode=extend) mode=assemble ;;\n\
               esac\n\
             done\n\
             exec {} \"$mode\" \"$@\"\n",
            q
        ),
        ShimKind::Prodigal => format!(
            "#!/bin/sh\n# Auto-generated by danaseq-rs install-shims (prodigal -> orfcall-rs)\n\
             argc=$#\n\
             i=0\n\
             while [ \"$i\" -lt \"$argc\" ]; do\n\
               arg=\"$1\"\n\
               shift\n\
               i=$((i + 1))\n\
               case \"$arg\" in\n\
                 -p)\n\
                   if [ \"$i\" -ge \"$argc\" ]; then\n\
                     printf 'prodigal shim: -p requires a mode argument (only \"meta\" / \"anon\" is supported)\\n' >&2\n\
                     exit 2\n\
                   fi\n\
                   val=\"$1\"\n\
                   shift\n\
                   i=$((i + 1))\n\
                   case \"$val\" in\n\
                     meta|anon)\n\
                       ;;\n\
                     *)\n\
                       printf 'prodigal shim: unsupported -p mode \"%s\" (orfcall-rs only supports metagenomic mode: -p meta)\\n' \"$val\" >&2\n\
                       exit 2\n\
                       ;;\n\
                   esac\n\
                   ;;\n\
                 -pmeta|-panon)\n\
                   ;;\n\
                 -p*)\n\
                   printf 'prodigal shim: unsupported flag \"%s\" (orfcall-rs only supports metagenomic mode: -p meta)\\n' \"$arg\" >&2\n\
                   exit 2\n\
                   ;;\n\
                 -f)\n\
                   if [ \"$i\" -ge \"$argc\" ]; then\n\
                     printf 'prodigal shim: -f requires a format argument (only \"gff\" is supported)\\n' >&2\n\
                     exit 2\n\
                   fi\n\
                   val=\"$1\"\n\
                   shift\n\
                   i=$((i + 1))\n\
                   case \"$val\" in\n\
                     gff|gff3)\n\
                       ;;\n\
                     *)\n\
                       printf 'prodigal shim: unsupported output format \"-f %s\" (orfcall-rs only supports -f gff)\\n' \"$val\" >&2\n\
                       exit 2\n\
                       ;;\n\
                   esac\n\
                   ;;\n\
                 -fgff|-fgff3)\n\
                   ;;\n\
                 -f*)\n\
                   printf 'prodigal shim: unsupported flag \"%s\" (orfcall-rs only supports -f gff)\\n' \"$arg\" >&2\n\
                   exit 2\n\
                   ;;\n\
                 -s|-s*|-w|-w*)\n\
                   printf 'prodigal shim: unsupported Prodigal flag \"%s\"\\n' \"$arg\" >&2\n\
                   exit 2\n\
                   ;;\n\
                 -t|-t*)\n\
                   printf 'prodigal shim: unsupported Prodigal training-file flag \"%s\" (use --threads with orfcall-rs for thread count)\\n' \"$arg\" >&2\n\
                   exit 2\n\
                   ;;\n\
                 -v)\n\
                   set -- \"$@\" --version\n\
                   ;;\n\
                 *)\n\
                   set -- \"$@\" \"$arg\"\n\
                   ;;\n\
               esac\n\
             done\n\
             exec {} \"$@\"\n",
            q
        ),
        ShimKind::Barrnap => format!(
            "#!/bin/sh\n# Auto-generated by danaseq-rs install-shims (barrnap -> rrna-sort-rs scan)\n\
             argc=$#\n\
             i=0\n\
             while [ \"$i\" -lt \"$argc\" ]; do\n\
               arg=\"$1\"\n\
               shift\n\
               i=$((i + 1))\n\
               case \"$arg\" in\n\
                 --quiet|-q|--incseq)\n\
                   continue\n\
                   ;;\n\
                 --kingdom)\n\
                   if [ \"$i\" -ge \"$argc\" ]; then\n\
                     printf 'barrnap shim: --kingdom requires a value (bac, bacteria, arc, archaea, or all)\\n' >&2\n\
                     exit 2\n\
                   fi\n\
                   kval=\"$1\"\n\
                   shift\n\
                   i=$((i + 1))\n\
                   case \"$kval\" in\n\
                     [bB][aA][cC]|[bB][aA][cC][tT][eE][rR][iI][aA]|[aA][rR][cC]|[aA][rR][cC][hH][aA][eE][aA]|[aA][lL][lL])\n\
                       set -- \"$@\" --kingdom \"$kval\"\n\
                       ;;\n\
                     *)\n\
                       printf 'barrnap shim: unsupported --kingdom value \"%s\" (expected bac, bacteria, arc, archaea, or all)\\n' \"$kval\" >&2\n\
                       exit 2\n\
                       ;;\n\
                   esac\n\
                   ;;\n\
                 --kingdom=*)\n\
                   kval=\"${{arg#--kingdom=}}\"\n\
                   case \"$kval\" in\n\
                     \"\")\n\
                       printf 'barrnap shim: --kingdom requires a value (bac, bacteria, arc, archaea, or all)\\n' >&2\n\
                       exit 2\n\
                       ;;\n\
                     [bB][aA][cC]|[bB][aA][cC][tT][eE][rR][iI][aA]|[aA][rR][cC]|[aA][rR][cC][hH][aA][eE][aA]|[aA][lL][lL])\n\
                       set -- \"$@\" --kingdom \"$kval\"\n\
                       ;;\n\
                     *)\n\
                       printf 'barrnap shim: unsupported --kingdom value \"%s\" (expected bac, bacteria, arc, archaea, or all)\\n' \"$kval\" >&2\n\
                       exit 2\n\
                       ;;\n\
                   esac\n\
                   ;;\n\
                 *)\n\
                   set -- \"$@\" \"$arg\"\n\
                   ;;\n\
               esac\n\
             done\n\
             exec {} scan \"$@\"\n",
            q
        ),
        ShimKind::Filtlong => format!(
            "#!/bin/sh\n# Auto-generated by danaseq-rs install-shims (filtlong -> filtlong-rs filter)\n\
             case \"$1\" in\n\
               filter|validate|stats|-h|--help|-V|--version)\n\
                 exec {} \"$@\"\n\
                 ;;\n\
               *)\n\
                 exec {} filter \"$@\"\n\
                 ;;\n\
             esac\n",
            q, q
        ),
    }
}

fn resolve_target_path(target: &Path) -> PathBuf {
    if let Ok(canon) = fs::canonicalize(target) {
        return canon;
    }
    if target.is_relative() {
        if let Ok(cwd) = std::env::current_dir() {
            return cwd.join(target);
        }
    }
    target.to_path_buf()
}

struct DiscoveredTarget {
    raw_entry: PathBuf,
    resolved: PathBuf,
    dev_ino: Option<(u64, u64)>,
}

enum PlannedAction {
    Symlink,
    PosixShim(String),
}

struct PlannedInstall {
    name: String,
    kind_str: &'static str,
    target_crate: String,
    target_bin: PathBuf,
    action: PlannedAction,
}

/// Installs drop-in shims and direct `<crate-name>` symlinks into `outdir`.
/// Validates every planned destination for source-executable, hard-link, symlink-alias,
/// and duplicate-output collisions before modifying any files.
pub fn install_shims(root: &Path, outdir: &Path) -> Result<ShimReport, String> {
    if let Ok(meta) = fs::metadata(outdir) {
        if !meta.is_dir() {
            return Err(format!(
                "shim output path {} exists and is not a directory",
                outdir.display()
            ));
        }
    }

    let canonical_root = fs::canonicalize(root).unwrap_or_else(|_| root.to_path_buf());
    let bins: BTreeMap<String, DiscoveredTarget> = discover_binaries(&canonical_root)
        .into_iter()
        .map(|(k, raw_path)| {
            let raw_entry = canonical_entry_path(&raw_path);
            let resolved = resolve_target_path(&raw_path);
            let dev_ino = file_dev_ino(&resolved);
            (
                k,
                DiscoveredTarget {
                    raw_entry,
                    resolved,
                    dev_ino,
                },
            )
        })
        .collect();

    let mut planned = Vec::new();
    let mut skipped = Vec::new();

    for spec in DROPIN_SHIMS {
        let Some(target) = bins.get(spec.crate_name) else {
            skipped.push((
                spec.shim_name.to_string(),
                format!("crate binary '{}' not found", spec.crate_name),
            ));
            continue;
        };
        let (kind_str, action) = match spec.kind {
            ShimKind::Symlink => ("symlink", PlannedAction::Symlink),
            _ => (
                "posix-shim",
                PlannedAction::PosixShim(render_shim_script(&spec.kind, &target.resolved)),
            ),
        };
        planned.push(PlannedInstall {
            name: spec.shim_name.to_string(),
            kind_str,
            target_crate: spec.crate_name.to_string(),
            target_bin: target.resolved.clone(),
            action,
        });
    }

    // Expose every compiled registered crate binary directly by its canonical crate name.
    let mut linked_crates = BTreeSet::new();
    for spec in TOOL_REGISTRY {
        let Some(target) = bins.get(spec.name) else {
            continue;
        };
        linked_crates.insert(spec.name.to_string());
        planned.push(PlannedInstall {
            name: spec.name.to_string(),
            kind_str: "crate-symlink",
            target_crate: spec.name.to_string(),
            target_bin: target.resolved.clone(),
            action: PlannedAction::Symlink,
        });
    }

    // Also expose any extra discovered binaries outside the static registry.
    for (crate_name, target) in &bins {
        if linked_crates.contains(crate_name) {
            continue;
        }
        planned.push(PlannedInstall {
            name: crate_name.clone(),
            kind_str: "crate-symlink",
            target_crate: crate_name.clone(),
            target_bin: target.resolved.clone(),
            action: PlannedAction::Symlink,
        });
    }

    // Validate all planned destinations before creating, unlinking, or writing anything.
    let resolved_outdir = resolve_path_follow(outdir);
    let mut seen_dests: BTreeMap<PathBuf, String> = BTreeMap::new();
    for item in &planned {
        let dest_path = outdir.join(&item.name);
        let dest_entry = resolved_outdir.join(&item.name);
        if let Some(prev) = seen_dests.insert(dest_entry.clone(), item.name.clone()) {
            return Err(format!(
                "duplicate shim output path {} (planned by '{}' and '{}')",
                dest_path.display(),
                prev,
                item.name
            ));
        }

        let dest_lmeta = fs::symlink_metadata(&dest_path).ok();
        if let Some(ref lmeta) = dest_lmeta {
            if !lmeta.file_type().is_symlink() && lmeta.is_dir() {
                return Err(format!(
                    "refusing to replace directory {} with shim '{}'",
                    dest_path.display(),
                    item.name
                ));
            }
        }

        for (crate_name, target) in &bins {
            if dest_entry == target.resolved || dest_entry == target.raw_entry {
                return Err(format!(
                    "refusing to overwrite source executable '{}' ({}) when installing '{}' into {}; choose a separate --bin-dir",
                    crate_name,
                    target.resolved.display(),
                    item.name,
                    outdir.display()
                ));
            }
            if let (Some(ref lmeta), Some(t_id)) = (&dest_lmeta, target.dev_ino) {
                if !lmeta.file_type().is_symlink() && (lmeta.dev(), lmeta.ino()) == t_id {
                    return Err(format!(
                        "refusing to overwrite source executable / hard link '{}' at {} (same inode as {}) when installing '{}'; choose a separate --bin-dir",
                        crate_name,
                        dest_path.display(),
                        target.resolved.display(),
                        item.name
                    ));
                }
            }
        }
    }

    fs::create_dir_all(outdir)
        .map_err(|e| format!("failed to create {}: {}", outdir.display(), e))?;

    let mut installed = Vec::with_capacity(planned.len());
    for item in planned {
        let dest_path = outdir.join(&item.name);
        match item.action {
            PlannedAction::Symlink => {
                create_symlink_replace(&item.target_bin, &dest_path)?;
            }
            PlannedAction::PosixShim(script) => {
                write_posix_shim(&dest_path, &item.target_bin, &script)?;
            }
        }
        installed.push(InstalledShim {
            name: item.name,
            kind: item.kind_str,
            target_crate: item.target_crate,
            target_bin: item.target_bin,
        });
    }

    Ok(ShimReport { installed, skipped })
}
