//! Pure-Rust CheckM2 Specific Completeness Model (Keras 1D CNN), MinMaxScaler,
//! HDF5 v0 weight reader, NumPy `.npz` CSR reader, and sparse cosine-similarity router.
//!
//! Reads official CheckM2 1.1.0 model files (`specific_model_COMP.keras`, `scaler.sav`,
//! `min_ref_rsdata_v1.npz`) directly with zero Python, TensorFlow, or external crate dependencies.

use std::collections::HashMap;
use std::path::Path;

use crate::json::parse_json;
use crate::zlib::ZipArchive;

// ---------------------------------------------------------------------------
// 1. Scikit-learn MinMaxScaler pickle reader (`scaler.sav`)
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct MinMaxScaler {
    pub scale: Vec<f64>,
    pub min: Vec<f64>,
    pub clip: bool,
}

impl MinMaxScaler {
    /// Parses a scikit-learn `MinMaxScaler` pickle (protocol 4) and extracts `scale_` and `min_`.
    pub fn from_pickle_file(path: &Path) -> Result<Self, String> {
        let bytes = std::fs::read(path)
            .map_err(|e| format!("Failed to read scaler '{}': {}", path.display(), e))?;
        Self::from_pickle_bytes(&bytes)
    }

    pub fn from_pickle_bytes(data: &[u8]) -> Result<Self, String> {
        // Walk pickle protocol-4 opcodes, tracking attribute string names and capturing
        // BINBYTES / BINBYTES8 payloads belonging to `scale_` and `min_`.
        let mut pos: usize = 0;
        let mut current_attr: Option<String> = None;
        let mut scale: Option<Vec<f64>> = None;
        let mut min: Option<Vec<f64>> = None;
        let mut clip = false;
        let mut expect_clip_bool = false;

        while pos < data.len() {
            let op = data[pos];
            pos += 1;
            match op {
                0x80 => pos += 1,                // PROTO (1 byte)
                0x95 => pos += 8,                // FRAME (8 bytes)
                0x2e => break,                   // STOP
                0x8c => {
                    // SHORT_BINUNICODE: 1-byte length + UTF-8
                    if pos >= data.len() {
                        break;
                    }
                    let len = data[pos] as usize;
                    pos += 1;
                    if pos + len > data.len() {
                        break;
                    }
                    let s = String::from_utf8_lossy(&data[pos..pos + len]).into_owned();
                    pos += len;
                    if s == "clip" {
                        expect_clip_bool = true;
                    } else if matches!(
                        s.as_str(),
                        "scale_" | "min_" | "data_min_" | "data_max_" | "feature_range" | "copy"
                    ) {
                        current_attr = Some(s);
                        expect_clip_bool = false;
                    }
                }
                0x8d => {
                    // BINUNICODE8: 8-byte length + UTF-8
                    if pos + 8 > data.len() {
                        break;
                    }
                    let len = u64_le(data, pos) as usize;
                    pos += 8;
                    if pos + len > data.len() {
                        break;
                    }
                    let s = String::from_utf8_lossy(&data[pos..pos + len]).into_owned();
                    pos += len;
                    if matches!(s.as_str(), "scale_" | "min_" | "data_min_" | "data_max_") {
                        current_attr = Some(s);
                    }
                }
                0x58 => {
                    // BINUNICODE: 4-byte length + UTF-8
                    if pos + 4 > data.len() {
                        break;
                    }
                    let len = u32_le(data, pos) as usize;
                    pos += 4;
                    if pos + len > data.len() {
                        break;
                    }
                    let s = String::from_utf8_lossy(&data[pos..pos + len]).into_owned();
                    pos += len;
                    if matches!(s.as_str(), "scale_" | "min_" | "data_min_" | "data_max_") {
                        current_attr = Some(s);
                    }
                }
                0x43 => {
                    // SHORT_BINBYTES: 1-byte length + bytes
                    if pos >= data.len() {
                        break;
                    }
                    let len = data[pos] as usize;
                    pos += 1 + len;
                }
                0x42 => {
                    // BINBYTES: 4-byte length + raw bytes
                    if pos + 4 > data.len() {
                        break;
                    }
                    let len = u32_le(data, pos) as usize;
                    pos += 4;
                    if pos + len > data.len() {
                        break;
                    }
                    let payload = &data[pos..pos + len];
                    pos += len;
                    if len >= 8 && len % 8 == 0 {
                        if let Some(attr) = current_attr.as_deref() {
                            if attr == "scale_" && scale.is_none() {
                                scale = Some(bytes_to_f64_vec(payload));
                            } else if attr == "min_" && min.is_none() {
                                min = Some(bytes_to_f64_vec(payload));
                            }
                        }
                    }
                }
                0x8e => {
                    // BINBYTES8: 8-byte length + raw bytes
                    if pos + 8 > data.len() {
                        break;
                    }
                    let len = u64_le(data, pos) as usize;
                    pos += 8;
                    if pos + len > data.len() {
                        break;
                    }
                    let payload = &data[pos..pos + len];
                    pos += len;
                    if len >= 8 && len % 8 == 0 {
                        if let Some(attr) = current_attr.as_deref() {
                            if attr == "scale_" && scale.is_none() {
                                scale = Some(bytes_to_f64_vec(payload));
                            } else if attr == "min_" && min.is_none() {
                                min = Some(bytes_to_f64_vec(payload));
                            }
                        }
                    }
                }
                0x88 => {
                    // NEWTRUE
                    if expect_clip_bool {
                        clip = true;
                        expect_clip_bool = false;
                    }
                }
                0x89 => {
                    // NEWFALSE
                    if expect_clip_bool {
                        clip = false;
                        expect_clip_bool = false;
                    }
                }
                0x4b | 0x68 | 0x71 => pos += 1, // BININT1, BINGET, BINPUT
                0x4d => pos += 2,               // BININT2
                0x4a | 0x6a | 0x72 => pos += 4, // BININT, LONG_BINGET, LONG_BINPUT
                0x47 => pos += 8,               // BINFLOAT
                0x8a => {
                    // LONG1
                    if pos >= data.len() {
                        break;
                    }
                    let n = data[pos] as usize;
                    pos += 1 + n;
                }
                0x8b => {
                    // LONG4
                    if pos + 4 > data.len() {
                        break;
                    }
                    let n = u32_le(data, pos) as usize;
                    pos += 4 + n;
                }
                // Zero-argument opcodes (MARK, EMPTY_TUPLE, EMPTY_DICT, TUPLE, TUPLE1/2/3,
                // MEMOIZE, STACK_GLOBAL, NEWOBJ, REDUCE, BUILD, SETITEMS, NONE, etc.).
                0x28 | 0x29 | 0x7d | 0x74 | 0x85 | 0x86 | 0x87 | 0x94 | 0x93 | 0x81 | 0x52
                | 0x62 | 0x75 | 0x4e | 0x5d | 0x61 | 0x65 | 0x73 | 0x30 | 0x31 | 0x32 => {}
                other => {
                    return Err(format!(
                        "Unsupported pickle opcode 0x{:02x} at byte {} in scaler.sav",
                        other,
                        pos - 1
                    ));
                }
            }
        }

        let scale = scale.ok_or_else(|| "scaler.sav missing 'scale_' array".to_string())?;
        let min = min.ok_or_else(|| "scaler.sav missing 'min_' array".to_string())?;
        if scale.len() != min.len() {
            return Err(format!(
                "scaler.sav length mismatch: scale={} min={}",
                scale.len(),
                min.len()
            ));
        }
        Ok(Self { scale, min, clip })
    }

    /// Transforms a feature vector identically to `sklearn.preprocessing.MinMaxScaler.transform`.
    pub fn transform(&self, features: &[f64]) -> Vec<f64> {
        let n = features.len().min(self.scale.len());
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            let mut v = features[i] * self.scale[i] + self.min[i];
            if self.clip {
                v = v.clamp(0.0, 1.0);
            }
            out.push(v);
        }
        out
    }
}

// ---------------------------------------------------------------------------
// 2. Pure-Rust HDF5 v0 reader for Keras `model.weights.h5`
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
struct Hdf5Dataset {
    shape: Vec<usize>,
    data_offset: usize,
    data_size: usize,
}

struct Hdf5File<'a> {
    data: &'a [u8],
    datasets: HashMap<String, Hdf5Dataset>,
}

impl<'a> Hdf5File<'a> {
    fn parse(data: &'a [u8]) -> Result<Self, String> {
        const SIG: [u8; 8] = [137, 72, 68, 70, 13, 10, 26, 10];
        if data.len() < 96 || data[..8] != SIG {
            return Err("Invalid HDF5 signature".to_string());
        }
        let sb_ver = data[8];
        if sb_ver != 0 && sb_ver != 1 {
            return Err(format!("Unsupported HDF5 superblock version {}", sb_ver));
        }
        let sz_off = data[13];
        let sz_len = data[14];
        if sz_off != 8 || sz_len != 8 {
            return Err(format!(
                "Unsupported HDF5 offset/length sizes ({}, {})",
                sz_off, sz_len
            ));
        }
        // Root group symbol table entry starts at offset 56 (sb_ver=0) or 60 (sb_ver=1).
        let root_sym_off = if sb_ver == 0 { 56 } else { 60 };
        let root_hdr_addr = u64_le(data, root_sym_off + 8) as usize;
        let cache_type = u32_le(data, root_sym_off + 16);
        let mut reader = Self {
            data,
            datasets: HashMap::new(),
        };
        if cache_type == 1 {
            let btree_addr = u64_le(data, root_sym_off + 24) as usize;
            let heap_addr = u64_le(data, root_sym_off + 32) as usize;
            reader.walk_group("", btree_addr, heap_addr)?;
        } else {
            reader.walk_object("", root_hdr_addr)?;
        }
        Ok(reader)
    }

    fn walk_group(&mut self, prefix: &str, btree_addr: usize, heap_addr: usize) -> Result<(), String> {
        let heap_data_addr = self.read_local_heap_data_addr(heap_addr)?;
        let snod_addrs = self.collect_btree_snods(btree_addr)?;
        for snod_addr in snod_addrs {
            if snod_addr + 8 > self.data.len() || &self.data[snod_addr..snod_addr + 4] != b"SNOD" {
                return Err(format!("Invalid HDF5 SNOD at 0x{:x}", snod_addr));
            }
            let num_symbols = u16_le(self.data, snod_addr + 6) as usize;
            let mut off = snod_addr + 8;
            for _ in 0..num_symbols {
                if off + 40 > self.data.len() {
                    return Err("Truncated HDF5 symbol table entry".to_string());
                }
                let link_name_off = u64_le(self.data, off) as usize;
                let obj_hdr_addr = u64_le(self.data, off + 8) as usize;
                let cache_type = u32_le(self.data, off + 16);
                let child_btree = u64_le(self.data, off + 24) as usize;
                let child_heap = u64_le(self.data, off + 32) as usize;
                off += 40;

                let name = self.read_cstr(heap_data_addr + link_name_off)?;
                let full_path = if prefix.is_empty() {
                    name
                } else {
                    format!("{}/{}", prefix, name)
                };
                if cache_type == 1 {
                    self.walk_group(&full_path, child_btree, child_heap)?;
                } else {
                    self.walk_object(&full_path, obj_hdr_addr)?;
                }
            }
        }
        Ok(())
    }

    fn read_local_heap_data_addr(&self, heap_addr: usize) -> Result<usize, String> {
        if heap_addr + 32 > self.data.len() || &self.data[heap_addr..heap_addr + 4] != b"HEAP" {
            return Err(format!("Invalid HDF5 HEAP at 0x{:x}", heap_addr));
        }
        Ok(u64_le(self.data, heap_addr + 24) as usize)
    }

    fn collect_btree_snods(&self, btree_addr: usize) -> Result<Vec<usize>, String> {
        if btree_addr + 24 > self.data.len() || &self.data[btree_addr..btree_addr + 4] != b"TREE" {
            return Err(format!("Invalid HDF5 TREE at 0x{:x}", btree_addr));
        }
        let node_type = self.data[btree_addr + 4];
        let node_level = self.data[btree_addr + 5];
        let entries_used = u16_le(self.data, btree_addr + 6) as usize;
        if node_type != 0 {
            return Err(format!("Unexpected HDF5 B-tree node_type {}", node_type));
        }
        let mut out = Vec::new();
        let mut off = btree_addr + 24;
        for _ in 0..entries_used {
            // Each entry in a group B-tree is (key: 8 bytes, child_addr: 8 bytes).
            if off + 16 > self.data.len() {
                return Err("Truncated HDF5 B-tree entry".to_string());
            }
            let child_addr = u64_le(self.data, off + 8) as usize;
            off += 16;
            if node_level == 0 {
                out.push(child_addr);
            } else {
                out.extend(self.collect_btree_snods(child_addr)?);
            }
        }
        Ok(out)
    }

    fn walk_object(&mut self, full_path: &str, hdr_addr: usize) -> Result<(), String> {
        if hdr_addr + 16 > self.data.len() {
            return Err(format!("Invalid HDF5 object header address 0x{:x}", hdr_addr));
        }
        let version = self.data[hdr_addr];
        if version != 1 {
            return Err(format!(
                "Unsupported HDF5 object header version {} at '{}' (0x{:x})",
                version, full_path, hdr_addr
            ));
        }
        let hdr_size = u32_le(self.data, hdr_addr + 8) as usize;
        let mut blocks: Vec<(usize, usize)> = vec![(hdr_addr + 16, hdr_size)];
        let mut group_sym: Option<(usize, usize)> = None;
        let mut shape: Option<Vec<usize>> = None;
        let mut layout: Option<(usize, usize)> = None;

        let mut bi = 0;
        while bi < blocks.len() {
            let (start, len) = blocks[bi];
            bi += 1;
            let end = (start + len).min(self.data.len());
            let mut p = start;
            while p + 8 <= end {
                let msg_type = u16_le(self.data, p);
                let msg_size = u16_le(self.data, p + 2) as usize;
                let msg_start = p + 8;
                let msg_end = msg_start + msg_size;
                if msg_end > end {
                    break;
                }
                match msg_type {
                    0x0000 => {} // NIL
                    0x0001 => {
                        // Dataspace message
                        if msg_size >= 8 {
                            let ver = self.data[msg_start];
                            let rank = self.data[msg_start + 1] as usize;
                            let dims_off = if ver == 1 { msg_start + 8 } else { msg_start + 4 };
                            if dims_off + rank * 8 <= msg_end {
                                let mut dims = Vec::with_capacity(rank);
                                for d in 0..rank {
                                    dims.push(u64_le(self.data, dims_off + d * 8) as usize);
                                }
                                shape = Some(dims);
                            }
                        }
                    }
                    0x0008 => {
                        // Data Layout message
                        if msg_size >= 2 {
                            let ver = self.data[msg_start];
                            if (ver == 3 || ver == 4) && msg_size >= 18 {
                                let class = self.data[msg_start + 1];
                                if class == 1 {
                                    // Contiguous storage
                                    let addr = u64_le(self.data, msg_start + 2) as usize;
                                    let size = u64_le(self.data, msg_start + 10) as usize;
                                    layout = Some((addr, size));
                                }
                            }
                        }
                    }
                    0x0010 => {
                        // Object Header Continuation message
                        if msg_size >= 16 {
                            let cont_off = u64_le(self.data, msg_start) as usize;
                            let cont_len = u64_le(self.data, msg_start + 8) as usize;
                            blocks.push((cont_off, cont_len));
                        }
                    }
                    0x0011 => {
                        // Symbol Table message (indicates a Group)
                        if msg_size >= 16 {
                            let btree_addr = u64_le(self.data, msg_start) as usize;
                            let heap_addr = u64_le(self.data, msg_start + 8) as usize;
                            group_sym = Some((btree_addr, heap_addr));
                        }
                    }
                    _ => {}
                }
                // v1 header messages are padded to 8-byte boundaries.
                let padded = (msg_size + 7) & !7;
                p = msg_start + padded;
            }
        }

        if let Some((btree_addr, heap_addr)) = group_sym {
            self.walk_group(full_path, btree_addr, heap_addr)?;
        } else if let (Some(dims), Some((addr, size))) = (shape, layout) {
            if addr + size > self.data.len() {
                return Err(format!(
                    "HDF5 dataset '{}' payload [{}..{}] out of bounds",
                    full_path,
                    addr,
                    addr + size
                ));
            }
            self.datasets.insert(
                full_path.to_string(),
                Hdf5Dataset {
                    shape: dims,
                    data_offset: addr,
                    data_size: size,
                },
            );
        }
        Ok(())
    }

    fn read_cstr(&self, off: usize) -> Result<String, String> {
        if off >= self.data.len() {
            return Err("HDF5 local heap string offset out of bounds".to_string());
        }
        let end = self.data[off..]
            .iter()
            .position(|&b| b == 0)
            .map(|p| off + p)
            .unwrap_or(self.data.len());
        Ok(String::from_utf8_lossy(&self.data[off..end]).into_owned())
    }

    fn read_f32_tensor(&self, path: &str) -> Result<(Vec<usize>, Vec<f32>), String> {
        let ds = self
            .datasets
            .get(path)
            .ok_or_else(|| format!("HDF5 dataset '{}' not found in model.weights.h5", path))?;
        if ds.data_size % 4 != 0 {
            return Err(format!("HDF5 dataset '{}' size not multiple of 4", path));
        }
        let n = ds.data_size / 4;
        let mut out = Vec::with_capacity(n);
        let slice = &self.data[ds.data_offset..ds.data_offset + ds.data_size];
        for chunk in slice.chunks_exact(4) {
            out.push(f32::from_le_bytes([chunk[0], chunk[1], chunk[2], chunk[3]]));
        }
        Ok((ds.shape.clone(), out))
    }
}

// ---------------------------------------------------------------------------
// 3. Pure-Rust Keras Sequential 1D CNN Evaluator (`specific_model_COMP.keras`)
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Activation {
    Linear,
    Relu,
    Sigmoid,
}

#[derive(Clone, Debug)]
enum Layer {
    Conv1D {
        kernel_size: usize,
        stride: usize,
        in_channels: usize,
        out_channels: usize,
        activation: Activation,
        kernel: Vec<f32>, // layout: [k][c_in][c_out]
        bias: Vec<f32>,
    },
    BatchNorm {
        channels: usize,
        scale: Vec<f32>,  // gamma / sqrt(moving_var + epsilon)
        offset: Vec<f32>, // beta - moving_mean * scale
    },
    Flatten,
    Dense {
        in_dim: usize,
        out_dim: usize,
        activation: Activation,
        kernel: Vec<f32>, // layout: [in][out]
        bias: Vec<f32>,
    },
}

#[derive(Clone, Debug)]
pub struct SpecificCnn {
    pub input_len: usize,
    layers: Vec<Layer>,
}

impl SpecificCnn {
    pub fn from_keras_file(path: &Path) -> Result<Self, String> {
        let zip = ZipArchive::from_file(path)?;
        let cfg_bytes = zip.read_entry("config.json")?;
        let h5_bytes = zip.read_entry("model.weights.h5")?;

        let cfg_str = std::str::from_utf8(&cfg_bytes)
            .map_err(|e| format!("Invalid UTF-8 in Keras config.json: {}", e))?;
        let cfg = parse_json(cfg_str)?;
        let h5 = Hdf5File::parse(&h5_bytes)?;

        let layer_cfgs = cfg
            .get("config")
            .and_then(|c| c.get("layers"))
            .and_then(|l| l.as_array())
            .ok_or_else(|| "Keras config.json missing config.layers".to_string())?;

        let mut input_len: usize = 20021;
        let mut layers = Vec::new();

        for lcfg in layer_cfgs {
            let class_name = lcfg
                .get("class_name")
                .and_then(|v| v.as_str())
                .unwrap_or("");
            let c = lcfg
                .get("config")
                .ok_or_else(|| format!("Layer '{}' missing config", class_name))?;
            let name = c.get("name").and_then(|v| v.as_str()).unwrap_or("");

            match class_name {
                "InputLayer" => {
                    if let Some(bs) = c.get("batch_shape").and_then(|v| v.as_array()) {
                        if bs.len() >= 2 {
                            if let Some(len) = bs[1].as_usize() {
                                input_len = len;
                            }
                        }
                    }
                }
                "Conv1D" => {
                    let kernel_size = c
                        .get("kernel_size")
                        .and_then(|v| v.as_array())
                        .and_then(|a| a.first())
                        .and_then(|v| v.as_usize())
                        .ok_or_else(|| format!("Conv1D '{}' missing kernel_size", name))?;
                    let stride = c
                        .get("strides")
                        .and_then(|v| v.as_array())
                        .and_then(|a| a.first())
                        .and_then(|v| v.as_usize())
                        .unwrap_or(1);
                    let act = parse_activation(
                        c.get("activation").and_then(|v| v.as_str()).unwrap_or("linear"),
                    )?;
                    let (k_shape, kernel) =
                        h5.read_f32_tensor(&format!("layers/{}/vars/0", name))?;
                    let (_b_shape, bias) =
                        h5.read_f32_tensor(&format!("layers/{}/vars/1", name))?;
                    if k_shape.len() != 3 || k_shape[0] != kernel_size {
                        return Err(format!(
                            "Conv1D '{}' unexpected kernel shape {:?}",
                            name, k_shape
                        ));
                    }
                    layers.push(Layer::Conv1D {
                        kernel_size,
                        stride,
                        in_channels: k_shape[1],
                        out_channels: k_shape[2],
                        activation: act,
                        kernel,
                        bias,
                    });
                }
                "BatchNormalization" => {
                    let eps = c
                        .get("epsilon")
                        .and_then(|v| v.as_f64())
                        .unwrap_or(0.001) as f32;
                    let (_, gamma) = h5.read_f32_tensor(&format!("layers/{}/vars/0", name))?;
                    let (_, beta) = h5.read_f32_tensor(&format!("layers/{}/vars/1", name))?;
                    let (_, mean) = h5.read_f32_tensor(&format!("layers/{}/vars/2", name))?;
                    let (_, var) = h5.read_f32_tensor(&format!("layers/{}/vars/3", name))?;
                    let ch = gamma.len();
                    let mut scale = Vec::with_capacity(ch);
                    let mut offset = Vec::with_capacity(ch);
                    for i in 0..ch {
                        let s = gamma[i] / (var[i] + eps).sqrt();
                        scale.push(s);
                        offset.push(beta[i] - mean[i] * s);
                    }
                    layers.push(Layer::BatchNorm {
                        channels: ch,
                        scale,
                        offset,
                    });
                }
                "Flatten" => {
                    layers.push(Layer::Flatten);
                }
                "Dense" => {
                    let act = parse_activation(
                        c.get("activation").and_then(|v| v.as_str()).unwrap_or("linear"),
                    )?;
                    let (k_shape, kernel) =
                        h5.read_f32_tensor(&format!("layers/{}/vars/0", name))?;
                    let (_b_shape, bias) =
                        h5.read_f32_tensor(&format!("layers/{}/vars/1", name))?;
                    if k_shape.len() != 2 {
                        return Err(format!(
                            "Dense '{}' unexpected kernel shape {:?}",
                            name, k_shape
                        ));
                    }
                    layers.push(Layer::Dense {
                        in_dim: k_shape[0],
                        out_dim: k_shape[1],
                        activation: act,
                        kernel,
                        bias,
                    });
                }
                other => {
                    return Err(format!("Unsupported Keras layer class '{}'", other));
                }
            }
        }

        Ok(Self { input_len, layers })
    }

    /// Runs a single genome's scaled feature vector (`[0..specific_len]`) through the CNN.
    /// Returns completeness on the 0..100 scale matching `modelProcessing.py:run_prediction_specific`.
    pub fn predict_one(&self, scaled_features: &[f64]) -> f64 {
        let len = self.input_len.min(scaled_features.len());
        let mut buf: Vec<f32> = Vec::with_capacity(self.input_len);
        for i in 0..len {
            buf.push(scaled_features[i] as f32);
        }
        buf.resize(self.input_len, 0.0f32);
        let mut cur_len = self.input_len;
        let mut cur_ch = 1usize;

        for layer in &self.layers {
            match layer {
                Layer::Conv1D {
                    kernel_size,
                    stride,
                    in_channels,
                    out_channels,
                    activation,
                    kernel,
                    bias,
                } => {
                    debug_assert_eq!(cur_ch, *in_channels);
                    let out_len = (cur_len - *kernel_size) / *stride + 1;
                    let mut next = vec![0.0f32; out_len * *out_channels];
                    let oc = *out_channels;
                    let ic = *in_channels;
                    let ks = *kernel_size;
                    let st = *stride;

                    for t in 0..out_len {
                        let out_row = &mut next[t * oc..(t + 1) * oc];
                        out_row.copy_from_slice(bias);
                        let base_t = t * st;
                        for k in 0..ks {
                            let in_off = (base_t + k) * ic;
                            let k_off = k * ic;
                            for c in 0..ic {
                                let xv = buf[in_off + c];
                                if xv != 0.0 {
                                    let w_start = (k_off + c) * oc;
                                    let w_row = &kernel[w_start..w_start + oc];
                                    for o in 0..oc {
                                        out_row[o] += xv * w_row[o];
                                    }
                                }
                            }
                        }
                        if *activation == Activation::Relu {
                            for v in out_row.iter_mut() {
                                if *v < 0.0 {
                                    *v = 0.0;
                                }
                            }
                        } else if *activation == Activation::Sigmoid {
                            for v in out_row.iter_mut() {
                                *v = 1.0 / (1.0 + (-*v).exp());
                            }
                        }
                    }
                    buf = next;
                    cur_len = out_len;
                    cur_ch = oc;
                }
                Layer::BatchNorm {
                    channels,
                    scale,
                    offset,
                } => {
                    let ch = *channels;
                    for chunk in buf.chunks_exact_mut(ch) {
                        for c in 0..ch {
                            chunk[c] = chunk[c] * scale[c] + offset[c];
                        }
                    }
                }
                Layer::Flatten => {
                    cur_ch = cur_len * cur_ch;
                    cur_len = 1;
                }
                Layer::Dense {
                    in_dim,
                    out_dim,
                    activation,
                    kernel,
                    bias,
                } => {
                    let od = *out_dim;
                    let mut next = bias.clone();
                    for i in 0..*in_dim {
                        let xv = buf[i];
                        if xv != 0.0 {
                            let w_row = &kernel[i * od..(i + 1) * od];
                            for o in 0..od {
                                next[o] += xv * w_row[o];
                            }
                        }
                    }
                    match activation {
                        Activation::Linear => {}
                        Activation::Relu => {
                            for v in next.iter_mut() {
                                if *v < 0.0 {
                                    *v = 0.0;
                                }
                            }
                        }
                        Activation::Sigmoid => {
                            for v in next.iter_mut() {
                                *v = 1.0 / (1.0 + (-*v).exp());
                            }
                        }
                    }
                    buf = next;
                    cur_len = 1;
                    cur_ch = od;
                }
            }
        }

        let raw_prob = buf.first().copied().unwrap_or(0.0) as f64;
        let comp = raw_prob * 100.0;
        if comp < 0.0 {
            0.0
        } else {
            comp
        }
    }

    pub fn predict_batch(&self, scaled_rows: &[Vec<f64>], threads: usize) -> Vec<f64> {
        let n = scaled_rows.len();
        if n == 0 {
            return Vec::new();
        }
        let n_threads = threads.max(1).min(n);
        if n_threads <= 1 || n < 2 {
            return scaled_rows.iter().map(|r| self.predict_one(r)).collect();
        }
        let mut out = vec![0.0f64; n];
        let chunk_size = (n + n_threads - 1) / n_threads;
        std::thread::scope(|s| {
            for (ci, out_chunk) in out.chunks_mut(chunk_size).enumerate() {
                let start = ci * chunk_size;
                let in_chunk = &scaled_rows[start..start + out_chunk.len()];
                s.spawn(move || {
                    for (dst, row) in out_chunk.iter_mut().zip(in_chunk.iter()) {
                        *dst = self.predict_one(row);
                    }
                });
            }
        });
        out
    }
}

fn parse_activation(s: &str) -> Result<Activation, String> {
    match s {
        "linear" => Ok(Activation::Linear),
        "relu" => Ok(Activation::Relu),
        "sigmoid" => Ok(Activation::Sigmoid),
        other => Err(format!("Unsupported Keras activation '{}'", other)),
    }
}

// ---------------------------------------------------------------------------
// 4. Pure-Rust `.npz` Sparse CSR Reference Matrix & Cosine Similarity Router
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct SparseRefMatrix {
    pub num_rows: usize,
    pub max_col: usize,
    pub indptr: Vec<usize>,
    pub indices: Vec<u32>,
    pub data: Vec<f64>,
    pub row_norms: Vec<f64>,
}

impl SparseRefMatrix {
    /// Loads CheckM2's `min_ref_rsdata_v1.npz` CSR matrix truncated to columns `< max_col` (20,021).
    pub fn from_npz_file(path: &Path, max_col: usize) -> Result<Self, String> {
        let zip = ZipArchive::from_file(path)?;
        let shape_bytes = zip.read_entry("shape.npy")?;
        let indptr_bytes = zip.read_entry("indptr.npy")?;
        let indices_bytes = zip.read_entry("indices.npy")?;
        let data_bytes = zip.read_entry("data.npy")?;

        let shape = parse_npy_i64(&shape_bytes)?;
        if shape.len() != 2 {
            return Err(format!("Unexpected CSR shape in npz: {:?}", shape));
        }
        let num_rows = shape[0] as usize;
        let raw_indptr = parse_npy_usize(&indptr_bytes)?;
        let raw_indices = parse_npy_u32(&indices_bytes)?;
        let raw_data = parse_npy_f64(&data_bytes)?;

        if raw_indptr.len() != num_rows + 1 {
            return Err(format!(
                "CSR indptr len {} != num_rows + 1 ({})",
                raw_indptr.len(),
                num_rows + 1
            ));
        }

        // Filter entries to columns < max_col (matches `self.ref_data[:, :20021]`) and
        // precompute each reference row's L2 norm.
        let mut indptr = Vec::with_capacity(num_rows + 1);
        let mut indices = Vec::with_capacity(raw_indices.len());
        let mut data = Vec::with_capacity(raw_data.len());
        let mut row_norms = Vec::with_capacity(num_rows);
        indptr.push(0);

        for r in 0..num_rows {
            let start = raw_indptr[r];
            let end = raw_indptr[r + 1];
            let mut norm_sq = 0.0f64;
            for k in start..end {
                let col = raw_indices[k] as usize;
                if col < max_col {
                    let v = raw_data[k];
                    indices.push(col as u32);
                    data.push(v);
                    norm_sq += v * v;
                }
            }
            indptr.push(indices.len());
            let norm = norm_sq.sqrt();
            row_norms.push(if norm == 0.0 { 1.0 } else { norm });
        }

        Ok(Self {
            num_rows,
            max_col,
            indptr,
            indices,
            data,
            row_norms,
        })
    }

    /// Computes maximum cosine similarity against all 5,300 CheckM2 reference genomes
    /// on scaled feature columns `[0..max_col]` (matching `modelPostprocessing.py`).
    pub fn max_cosine_similarity(&self, scaled_query: &[f64]) -> f64 {
        let len = self.max_col.min(scaled_query.len());
        let mut q_norm_sq = 0.0f64;
        for &v in &scaled_query[..len] {
            q_norm_sq += v * v;
        }
        let q_norm = {
            let n = q_norm_sq.sqrt();
            if n == 0.0 { 1.0 } else { n }
        };

        let mut best = f64::NEG_INFINITY;
        for r in 0..self.num_rows {
            let start = self.indptr[r];
            let end = self.indptr[r + 1];
            let mut dot = 0.0f64;
            for k in start..end {
                let col = self.indices[k] as usize;
                dot += self.data[k] * scaled_query[col];
            }
            let cos = dot / (self.row_norms[r] * q_norm);
            if cos > best {
                best = cos;
            }
        }
        if best.is_finite() {
            best
        } else {
            0.0
        }
    }

    pub fn max_cosine_batch(&self, scaled_rows: &[Vec<f64>], threads: usize) -> Vec<f64> {
        let n = scaled_rows.len();
        if n == 0 {
            return Vec::new();
        }
        let n_threads = threads.max(1).min(n);
        if n_threads <= 1 || n < 2 {
            return scaled_rows
                .iter()
                .map(|r| self.max_cosine_similarity(r))
                .collect();
        }
        let mut out = vec![0.0f64; n];
        let chunk_size = (n + n_threads - 1) / n_threads;
        std::thread::scope(|s| {
            for (ci, out_chunk) in out.chunks_mut(chunk_size).enumerate() {
                let start = ci * chunk_size;
                let in_chunk = &scaled_rows[start..start + out_chunk.len()];
                s.spawn(move || {
                    for (dst, row) in out_chunk.iter_mut().zip(in_chunk.iter()) {
                        *dst = self.max_cosine_similarity(row);
                    }
                });
            }
        });
        out
    }
}

/// Exact CheckM2 `modelPostprocessing.py:cosine_decider` routing rule.
pub fn cosine_decider(
    general: f64,
    specific: f64,
    cosine: f64,
    aa_length: f64,
) -> (f64, &'static str) {
    const GENERAL_LABEL: &str = "Gradient Boost (General Model)";
    const SPECIFIC_LABEL: &str = "Neural Network (Specific Model)";
    const AA_RATIO_CUTOFF: f64 = 1500.0;

    let meancomp = (general + specific) / 2.0;
    let aa_ratio = aa_length / meancomp;
    let novelty_ratio = general / (cosine * cosine);

    if meancomp < 55.0 && aa_ratio < AA_RATIO_CUTOFF {
        return (general, GENERAL_LABEL);
    }
    if meancomp > 90.0 {
        return if novelty_ratio < 160.0 {
            (specific, SPECIFIC_LABEL)
        } else {
            (general, GENERAL_LABEL)
        };
    }
    if meancomp > 80.0 {
        return if novelty_ratio < 165.0 {
            (specific, SPECIFIC_LABEL)
        } else {
            (general, GENERAL_LABEL)
        };
    }
    if meancomp > 70.0 {
        return if novelty_ratio < 165.0 {
            (specific, SPECIFIC_LABEL)
        } else {
            (general, GENERAL_LABEL)
        };
    }
    if meancomp > 60.0 {
        return if novelty_ratio < 170.0 {
            (specific, SPECIFIC_LABEL)
        } else {
            (general, GENERAL_LABEL)
        };
    }
    if meancomp > 50.0 {
        return if novelty_ratio < 175.0 {
            (specific, SPECIFIC_LABEL)
        } else {
            (general, GENERAL_LABEL)
        };
    }
    if meancomp > 40.0 {
        return if novelty_ratio < 175.0 {
            (specific, SPECIFIC_LABEL)
        } else {
            (general, GENERAL_LABEL)
        };
    }
    (specific, SPECIFIC_LABEL)
}

/// Exact CheckM2 `predictQuality.py:__flag_divergent_predictions` warning rule.
pub fn divergence_note(general: f64, specific: f64) -> String {
    let diff = (general - specific).abs();
    if specific < 50.0 || diff < 25.0 {
        "None".to_string()
    } else {
        format!(
            "Low confidence prediction - substantial ({}%) disagreement between completeness prediction models",
            diff as i64
        )
    }
}

// ---------------------------------------------------------------------------
// Minimal NumPy `.npy` parser helpers
// ---------------------------------------------------------------------------

fn parse_npy_header(bytes: &[u8]) -> Result<(String, usize), String> {
    if bytes.len() < 10 || &bytes[0..6] != b"\x93NUMPY" {
        return Err("Invalid .npy magic header".to_string());
    }
    let major = bytes[6];
    let (hdr_len, hdr_start) = if major == 1 {
        (u16_le(bytes, 8) as usize, 10usize)
    } else if major == 2 || major == 3 {
        if bytes.len() < 12 {
            return Err("Truncated .npy v2/v3 header".to_string());
        }
        (u32_le(bytes, 8) as usize, 12usize)
    } else {
        return Err(format!("Unsupported .npy version {}", major));
    };
    let data_start = hdr_start + hdr_len;
    if data_start > bytes.len() {
        return Err("Truncated .npy header dict".to_string());
    }
    let hdr = std::str::from_utf8(&bytes[hdr_start..data_start])
        .map_err(|_| "Non-UTF-8 .npy header".to_string())?;
    // Extract `'descr': '...'` value.
    let descr = extract_npy_descr(hdr)?;
    Ok((descr, data_start))
}

fn extract_npy_descr(hdr: &str) -> Result<String, String> {
    let key_pos = hdr
        .find("'descr'")
        .or_else(|| hdr.find("\"descr\""))
        .ok_or_else(|| format!("Missing descr in .npy header: {}", hdr))?;
    let after_colon = &hdr[key_pos..];
    let colon = after_colon
        .find(':')
        .ok_or_else(|| "Malformed .npy descr".to_string())?;
    let rest = after_colon[colon + 1..].trim_start();
    let quote = rest
        .chars()
        .next()
        .filter(|&c| c == '\'' || c == '"')
        .ok_or_else(|| "Missing quote in .npy descr".to_string())?;
    let inner = &rest[1..];
    let end = inner
        .find(quote)
        .ok_or_else(|| "Unterminated .npy descr string".to_string())?;
    Ok(inner[..end].to_string())
}

fn parse_npy_f64(bytes: &[u8]) -> Result<Vec<f64>, String> {
    let (descr, start) = parse_npy_header(bytes)?;
    let raw = &bytes[start..];
    match descr.as_str() {
        "<f8" | "f8" => Ok(bytes_to_f64_vec(raw)),
        "<f4" | "f4" => Ok(raw
            .chunks_exact(4)
            .map(|c| f32::from_le_bytes([c[0], c[1], c[2], c[3]]) as f64)
            .collect()),
        other => Err(format!("Unsupported float .npy descr '{}'", other)),
    }
}

fn parse_npy_i64(bytes: &[u8]) -> Result<Vec<i64>, String> {
    let (descr, start) = parse_npy_header(bytes)?;
    let raw = &bytes[start..];
    match descr.as_str() {
        "<i8" | "i8" => Ok(raw
            .chunks_exact(8)
            .map(|c| i64::from_le_bytes([c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7]]))
            .collect()),
        "<i4" | "i4" => Ok(raw
            .chunks_exact(4)
            .map(|c| i32::from_le_bytes([c[0], c[1], c[2], c[3]]) as i64)
            .collect()),
        other => Err(format!("Unsupported int .npy descr '{}'", other)),
    }
}

fn parse_npy_usize(bytes: &[u8]) -> Result<Vec<usize>, String> {
    Ok(parse_npy_i64(bytes)?
        .into_iter()
        .map(|v| v as usize)
        .collect())
}

fn parse_npy_u32(bytes: &[u8]) -> Result<Vec<u32>, String> {
    let (descr, start) = parse_npy_header(bytes)?;
    let raw = &bytes[start..];
    match descr.as_str() {
        "<i4" | "i4" => Ok(raw
            .chunks_exact(4)
            .map(|c| i32::from_le_bytes([c[0], c[1], c[2], c[3]]) as u32)
            .collect()),
        "<u4" | "u4" => Ok(raw
            .chunks_exact(4)
            .map(|c| u32::from_le_bytes([c[0], c[1], c[2], c[3]]))
            .collect()),
        "<i8" | "i8" => Ok(raw
            .chunks_exact(8)
            .map(|c| i64::from_le_bytes([c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7]]) as u32)
            .collect()),
        other => Err(format!("Unsupported index .npy descr '{}'", other)),
    }
}

fn bytes_to_f64_vec(raw: &[u8]) -> Vec<f64> {
    raw.chunks_exact(8)
        .map(|c| f64::from_le_bytes([c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7]]))
        .collect()
}

#[inline]
fn u16_le(b: &[u8], off: usize) -> u16 {
    u16::from_le_bytes([b[off], b[off + 1]])
}

#[inline]
fn u32_le(b: &[u8], off: usize) -> u32 {
    u32::from_le_bytes([b[off], b[off + 1], b[off + 2], b[off + 3]])
}

#[inline]
fn u64_le(b: &[u8], off: usize) -> u64 {
    u64::from_le_bytes([
        b[off],
        b[off + 1],
        b[off + 2],
        b[off + 3],
        b[off + 4],
        b[off + 5],
        b[off + 6],
        b[off + 7],
    ])
}
