//! Low-level safe wrapper over system `libsqlite3` via direct FFI.
//!
//! Configures WAL journaling, prepared-statement batching, and exact
//! `danaSeq/nanopore_live` table schemas with zero Cargo dependencies.

use std::ffi::{CStr, CString};
use std::os::raw::{c_char, c_double, c_int, c_void};
use std::path::Path;
use std::ptr;

#[repr(C)]
struct Sqlite3Raw {
    _private: [u8; 0],
}

#[repr(C)]
struct Sqlite3StmtRaw {
    _private: [u8; 0],
}

const SQLITE_OK: c_int = 0;
const SQLITE_ROW: c_int = 100;
const SQLITE_DONE: c_int = 101;

const SQLITE_OPEN_READONLY: c_int = 0x0000_0001;
const SQLITE_OPEN_READWRITE: c_int = 0x0000_0002;
const SQLITE_OPEN_CREATE: c_int = 0x0000_0004;
const SQLITE_OPEN_FULLMUTEX: c_int = 0x0001_0000;

const SQLITE_NULL: c_int = 5;

// SQLITE_TRANSIENT = (void(*)(void*))-1 instructs SQLite to copy bound strings immediately.
const SQLITE_TRANSIENT: isize = -1;

#[link(name = "sqlite3")]
extern "C" {
    fn sqlite3_open_v2(
        filename: *const c_char,
        pp_db: *mut *mut Sqlite3Raw,
        flags: c_int,
        z_vfs: *const c_char,
    ) -> c_int;
    fn sqlite3_close_v2(db: *mut Sqlite3Raw) -> c_int;
    fn sqlite3_exec(
        db: *mut Sqlite3Raw,
        sql: *const c_char,
        callback: *const c_void,
        arg: *mut c_void,
        errmsg: *mut *mut c_char,
    ) -> c_int;
    fn sqlite3_free(ptr: *mut c_void);
    fn sqlite3_errmsg(db: *mut Sqlite3Raw) -> *const c_char;
    fn sqlite3_busy_timeout(db: *mut Sqlite3Raw, ms: c_int) -> c_int;
    fn sqlite3_libversion() -> *const c_char;

    fn sqlite3_prepare_v2(
        db: *mut Sqlite3Raw,
        z_sql: *const c_char,
        n_byte: c_int,
        pp_stmt: *mut *mut Sqlite3StmtRaw,
        pz_tail: *mut *const c_char,
    ) -> c_int;
    fn sqlite3_step(stmt: *mut Sqlite3StmtRaw) -> c_int;
    fn sqlite3_reset(stmt: *mut Sqlite3StmtRaw) -> c_int;
    fn sqlite3_clear_bindings(stmt: *mut Sqlite3StmtRaw) -> c_int;
    fn sqlite3_finalize(stmt: *mut Sqlite3StmtRaw) -> c_int;

    fn sqlite3_bind_text(
        stmt: *mut Sqlite3StmtRaw,
        idx: c_int,
        val: *const c_char,
        n_bytes: c_int,
        destructor: isize,
    ) -> c_int;
    fn sqlite3_bind_int64(stmt: *mut Sqlite3StmtRaw, idx: c_int, val: i64) -> c_int;
    fn sqlite3_bind_double(stmt: *mut Sqlite3StmtRaw, idx: c_int, val: c_double) -> c_int;
    fn sqlite3_bind_null(stmt: *mut Sqlite3StmtRaw, idx: c_int) -> c_int;

    fn sqlite3_column_type(stmt: *mut Sqlite3StmtRaw, col: c_int) -> c_int;
    fn sqlite3_column_text(stmt: *mut Sqlite3StmtRaw, col: c_int) -> *const u8;
    fn sqlite3_column_bytes(stmt: *mut Sqlite3StmtRaw, col: c_int) -> c_int;
    fn sqlite3_column_int64(stmt: *mut Sqlite3StmtRaw, col: c_int) -> i64;
    fn sqlite3_column_double(stmt: *mut Sqlite3StmtRaw, col: c_int) -> c_double;
}

pub fn sqlite_version() -> String {
    unsafe {
        let p = sqlite3_libversion();
        if p.is_null() {
            "unknown".to_string()
        } else {
            CStr::from_ptr(p).to_string_lossy().into_owned()
        }
    }
}

pub struct SqliteDb {
    raw: *mut Sqlite3Raw,
}

// Connection handle is only accessed by one owner at a time; FULLMUTEX also serializes access.
unsafe impl Send for SqliteDb {}

impl SqliteDb {
    pub fn open<P: AsRef<Path>>(path: P) -> Result<Self, String> {
        if let Some(parent) = path.as_ref().parent() {
            if !parent.as_os_str().is_empty() {
                std::fs::create_dir_all(parent)
                    .map_err(|e| format!("create_dir_all {:?}: {}", parent, e))?;
            }
        }
        let cpath = CString::new(path.as_ref().to_string_lossy().as_bytes())
            .map_err(|_| "invalid NUL byte in sqlite path".to_string())?;
        let mut raw: *mut Sqlite3Raw = ptr::null_mut();
        let rc = unsafe {
            sqlite3_open_v2(
                cpath.as_ptr(),
                &mut raw,
                SQLITE_OPEN_READWRITE | SQLITE_OPEN_CREATE | SQLITE_OPEN_FULLMUTEX,
                ptr::null(),
            )
        };
        if rc != SQLITE_OK {
            let msg = if raw.is_null() {
                format!("sqlite3_open_v2 failed with code {}", rc)
            } else {
                let s = unsafe { CStr::from_ptr(sqlite3_errmsg(raw)).to_string_lossy().into_owned() };
                unsafe { sqlite3_close_v2(raw) };
                s
            };
            return Err(format!("open {:?}: {}", path.as_ref(), msg));
        }
        let db = Self { raw };
        unsafe { sqlite3_busy_timeout(db.raw, 30_000) };
        db.exec(
            "PRAGMA journal_mode = WAL;\
             PRAGMA synchronous = NORMAL;\
             PRAGMA temp_store = MEMORY;\
             PRAGMA cache_size = -65536;\
             PRAGMA mmap_size = 268435456;",
        )?;
        Ok(db)
    }

    pub fn open_readonly<P: AsRef<Path>>(path: P) -> Result<Self, String> {
        let cpath = CString::new(path.as_ref().to_string_lossy().as_bytes())
            .map_err(|_| "invalid NUL byte in sqlite path".to_string())?;
        let mut raw: *mut Sqlite3Raw = ptr::null_mut();
        let rc = unsafe {
            sqlite3_open_v2(
                cpath.as_ptr(),
                &mut raw,
                SQLITE_OPEN_READONLY | SQLITE_OPEN_FULLMUTEX,
                ptr::null(),
            )
        };
        if rc != SQLITE_OK {
            let msg = if raw.is_null() {
                format!("sqlite3_open_v2(ro) failed with code {}", rc)
            } else {
                let s = unsafe { CStr::from_ptr(sqlite3_errmsg(raw)).to_string_lossy().into_owned() };
                unsafe { sqlite3_close_v2(raw) };
                s
            };
            return Err(format!("open_readonly {:?}: {}", path.as_ref(), msg));
        }
        let db = Self { raw };
        unsafe { sqlite3_busy_timeout(db.raw, 30_000) };
        let _ = db.exec("PRAGMA mmap_size = 268435456; PRAGMA temp_store = MEMORY;");
        Ok(db)
    }

    pub fn last_error(&self) -> String {
        unsafe {
            let p = sqlite3_errmsg(self.raw);
            if p.is_null() {
                "sqlite error".to_string()
            } else {
                CStr::from_ptr(p).to_string_lossy().into_owned()
            }
        }
    }

    pub fn exec(&self, sql: &str) -> Result<(), String> {
        let csql = CString::new(sql).map_err(|_| "NUL byte in SQL".to_string())?;
        let mut errmsg: *mut c_char = ptr::null_mut();
        let rc = unsafe {
            sqlite3_exec(self.raw, csql.as_ptr(), ptr::null(), ptr::null_mut(), &mut errmsg)
        };
        if rc != SQLITE_OK {
            let msg = if !errmsg.is_null() {
                let s = unsafe { CStr::from_ptr(errmsg).to_string_lossy().into_owned() };
                unsafe { sqlite3_free(errmsg as *mut c_void) };
                s
            } else {
                self.last_error()
            };
            return Err(format!("SQL error ({}): {}", rc, msg));
        }
        Ok(())
    }

    pub fn prepare<'a>(&'a self, sql: &str) -> Result<SqliteStmt<'a>, String> {
        let csql = CString::new(sql).map_err(|_| "NUL byte in prepared SQL".to_string())?;
        let mut stmt: *mut Sqlite3StmtRaw = ptr::null_mut();
        let rc = unsafe {
            sqlite3_prepare_v2(
                self.raw,
                csql.as_ptr(),
                sql.len() as c_int,
                &mut stmt,
                ptr::null_mut(),
            )
        };
        if rc != SQLITE_OK || stmt.is_null() {
            return Err(format!("prepare failed ({}): {} | SQL={}", rc, self.last_error(), sql));
        }
        Ok(SqliteStmt { db: self, raw: stmt })
    }

    pub fn begin(&self) -> Result<(), String> {
        self.exec("BEGIN IMMEDIATE")
    }

    pub fn commit(&self) -> Result<(), String> {
        self.exec("COMMIT")
    }

    pub fn rollback(&self) {
        let _ = self.exec("ROLLBACK");
    }

    pub fn query_i64(&self, sql: &str) -> Result<i64, String> {
        let mut stmt = self.prepare(sql)?;
        if stmt.step_row()? {
            Ok(stmt.col_i64(0))
        } else {
            Ok(0)
        }
    }

    #[allow(dead_code)]
    pub fn query_string_set(&self, sql: &str) -> Result<std::collections::HashSet<String>, String> {
        let mut stmt = self.prepare(sql)?;
        let mut out = std::collections::HashSet::new();
        while stmt.step_row()? {
            out.insert(stmt.col_string(0));
        }
        Ok(out)
    }

    pub fn table_exists(&self, table: &str) -> bool {
        let Ok(mut stmt) = self.prepare(
            "SELECT 1 FROM sqlite_master WHERE type = 'table' AND name = ?1 LIMIT 1",
        ) else {
            return false;
        };
        if stmt.bind_text(1, table).is_err() {
            return false;
        }
        matches!(stmt.step_row(), Ok(true))
    }

    pub fn table_columns(&self, table: &str) -> Vec<String> {
        let sql = format!("PRAGMA table_info(\"{}\")", table.replace('"', "\"\""));
        let Ok(mut stmt) = self.prepare(&sql) else {
            return Vec::new();
        };
        let mut cols = Vec::new();
        while let Ok(true) = stmt.step_row() {
            cols.push(stmt.col_string(1));
        }
        cols
    }
}

impl Drop for SqliteDb {
    fn drop(&mut self) {
        if !self.raw.is_null() {
            unsafe {
                sqlite3_close_v2(self.raw);
            }
            self.raw = ptr::null_mut();
        }
    }
}

pub struct SqliteStmt<'a> {
    db: &'a SqliteDb,
    raw: *mut Sqlite3StmtRaw,
}

impl<'a> SqliteStmt<'a> {
    #[inline]
    pub fn reset(&mut self) {
        unsafe {
            sqlite3_reset(self.raw);
            sqlite3_clear_bindings(self.raw);
        }
    }

    #[inline]
    pub fn bind_text(&mut self, idx: i32, val: &str) -> Result<(), String> {
        let rc = unsafe {
            sqlite3_bind_text(
                self.raw,
                idx as c_int,
                val.as_ptr() as *const c_char,
                val.len() as c_int,
                SQLITE_TRANSIENT,
            )
        };
        if rc != SQLITE_OK {
            return Err(format!("bind_text({}): {}", idx, self.db.last_error()));
        }
        Ok(())
    }

    #[allow(dead_code)]
    #[inline]
    pub fn bind_opt_text(&mut self, idx: i32, val: Option<&str>) -> Result<(), String> {
        match val {
            Some(s) => self.bind_text(idx, s),
            None => self.bind_null(idx),
        }
    }

    #[inline]
    pub fn bind_i64(&mut self, idx: i32, val: i64) -> Result<(), String> {
        let rc = unsafe { sqlite3_bind_int64(self.raw, idx as c_int, val) };
        if rc != SQLITE_OK {
            return Err(format!("bind_i64({}): {}", idx, self.db.last_error()));
        }
        Ok(())
    }

    #[inline]
    pub fn bind_opt_i64(&mut self, idx: i32, val: Option<i64>) -> Result<(), String> {
        match val {
            Some(v) => self.bind_i64(idx, v),
            None => self.bind_null(idx),
        }
    }

    #[inline]
    pub fn bind_f64(&mut self, idx: i32, val: f64) -> Result<(), String> {
        let rc = unsafe { sqlite3_bind_double(self.raw, idx as c_int, val) };
        if rc != SQLITE_OK {
            return Err(format!("bind_f64({}): {}", idx, self.db.last_error()));
        }
        Ok(())
    }

    #[inline]
    pub fn bind_opt_f64(&mut self, idx: i32, val: Option<f64>) -> Result<(), String> {
        match val {
            Some(v) if v.is_finite() => self.bind_f64(idx, v),
            _ => self.bind_null(idx),
        }
    }

    #[inline]
    pub fn bind_null(&mut self, idx: i32) -> Result<(), String> {
        let rc = unsafe { sqlite3_bind_null(self.raw, idx as c_int) };
        if rc != SQLITE_OK {
            return Err(format!("bind_null({}): {}", idx, self.db.last_error()));
        }
        Ok(())
    }

    #[inline]
    pub fn step_done(&mut self) -> Result<(), String> {
        let rc = unsafe { sqlite3_step(self.raw) };
        if rc != SQLITE_DONE && rc != SQLITE_ROW {
            return Err(format!("step_done ({}): {}", rc, self.db.last_error()));
        }
        Ok(())
    }

    #[inline]
    pub fn step_row(&mut self) -> Result<bool, String> {
        let rc = unsafe { sqlite3_step(self.raw) };
        match rc {
            SQLITE_ROW => Ok(true),
            SQLITE_DONE => Ok(false),
            _ => Err(format!("step_row ({}): {}", rc, self.db.last_error())),
        }
    }

    #[inline]
    pub fn col_is_null(&self, col: i32) -> bool {
        unsafe { sqlite3_column_type(self.raw, col as c_int) == SQLITE_NULL }
    }

    #[inline]
    pub fn col_i64(&self, col: i32) -> i64 {
        unsafe { sqlite3_column_int64(self.raw, col as c_int) }
    }

    #[allow(dead_code)]
    #[inline]
    pub fn col_opt_i64(&self, col: i32) -> Option<i64> {
        if self.col_is_null(col) {
            None
        } else {
            Some(self.col_i64(col))
        }
    }

    #[inline]
    pub fn col_f64(&self, col: i32) -> f64 {
        unsafe { sqlite3_column_double(self.raw, col as c_int) }
    }

    #[inline]
    pub fn col_opt_f64(&self, col: i32) -> Option<f64> {
        if self.col_is_null(col) {
            None
        } else {
            Some(self.col_f64(col))
        }
    }

    #[inline]
    pub fn col_string(&self, col: i32) -> String {
        unsafe {
            let p = sqlite3_column_text(self.raw, col as c_int);
            if p.is_null() {
                return String::new();
            }
            let n = sqlite3_column_bytes(self.raw, col as c_int) as usize;
            let bytes = std::slice::from_raw_parts(p, n);
            String::from_utf8_lossy(bytes).into_owned()
        }
    }

    #[inline]
    pub fn col_opt_string(&self, col: i32) -> Option<String> {
        if self.col_is_null(col) {
            None
        } else {
            Some(self.col_string(col))
        }
    }
}

impl<'a> Drop for SqliteStmt<'a> {
    fn drop(&mut self) {
        if !self.raw.is_null() {
            unsafe {
                sqlite3_finalize(self.raw);
            }
            self.raw = ptr::null_mut();
        }
    }
}

/// Canonical 136 reverse-complement-collapsed tetranucleotide column names
/// matching `db_integration.nf` and `tnfs.txt`.
pub const CANONICAL_TETRA_COLS: [&str; 137] = [
    "seqid", "AAAA", "AAAC", "AAAG", "AAAT", "AACA", "AACC", "AACG", "AACT", "AAGA", "AAGC",
    "AAGG", "AAGT", "AATA", "AATC", "AATG", "AATT", "ACAA", "ACAC", "ACAG", "ACAT", "ACCA",
    "ACCC", "ACCG", "ACCT", "ACGA", "ACGC", "ACGG", "ACGT", "ACTA", "ACTC", "ACTG", "AGAA",
    "AGAC", "AGAG", "AGAT", "AGCA", "AGCC", "AGCG", "AGCT", "AGGA", "AGGC", "AGGG", "AGTA",
    "AGTC", "AGTG", "ATAA", "ATAC", "ATAG", "ATAT", "ATCA", "ATCC", "ATCG", "ATGA", "ATGC",
    "ATGG", "ATTA", "ATTC", "ATTG", "CAAA", "CAAC", "CAAG", "CACA", "CACC", "CACG", "CAGA",
    "CAGC", "CAGG", "CATA", "CATC", "CATG", "CCAA", "CCAC", "CCAG", "CCCA", "CCCC", "CCCG",
    "CCGA", "CCGC", "CCGG", "CCTA", "CCTC", "CGAA", "CGAC", "CGAG", "CGCA", "CGCC", "CGCG",
    "CGGA", "CGGC", "CGTA", "CGTC", "CTAA", "CTAC", "CTAG", "CTCA", "CTCC", "CTGA", "CTGC",
    "CTTA", "CTTC", "GAAA", "GAAC", "GACA", "GACC", "GAGA", "GAGC", "GATA", "GATC", "GCAA",
    "GCAC", "GCCA", "GCCC", "GCGA", "GCGC", "GCTA", "GGAA", "GGAC", "GGCA", "GGCC", "GGGA",
    "GGTA", "GTAA", "GTAC", "GTCA", "GTGA", "GTTA", "TAAA", "TACA", "TAGA", "TATA", "TCAA",
    "TCCA", "TCGA", "TGAA", "TGCA", "TTAA",
];

/// Ensure all `danaSeq/nanopore_live` tables and lookup indexes exist.
pub fn ensure_schema(db: &SqliteDb) -> Result<(), String> {
    db.exec(
        "CREATE TABLE IF NOT EXISTS import_log (
            filename    TEXT PRIMARY KEY,
            imported_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP,
            file_size   INTEGER,
            mtime_secs  INTEGER,
            mtime_nanos INTEGER
        );

        CREATE TABLE IF NOT EXISTS kraken (
            seqid     TEXT PRIMARY KEY,
            taxid     INTEGER,
            taxa_name TEXT
        );

        CREATE TABLE IF NOT EXISTS krakenreport (
            percent   REAL,
            reads     INTEGER,
            direct    INTEGER,
            rank      TEXT,
            taxid     INTEGER,
            name      TEXT,
            level     INTEGER,
            flowcell  TEXT,
            barcode   TEXT,
            taxonomy  TEXT,
            rank_full TEXT
        );
        CREATE INDEX IF NOT EXISTS idx_krakenreport_rank ON krakenreport(rank);

        CREATE TABLE IF NOT EXISTS sendsketch (
            read_id  TEXT PRIMARY KEY,
            status   TEXT,
            ani      REAL,
            ref_name TEXT,
            lineage  TEXT
        );
        CREATE INDEX IF NOT EXISTS idx_sendsketch_status ON sendsketch(status);

        CREATE TABLE IF NOT EXISTS stats (
            seqid  TEXT PRIMARY KEY,
            length INTEGER
        );

        CREATE TABLE IF NOT EXISTS read_lengths (
            seqid  TEXT PRIMARY KEY,
            length INTEGER,
            mean_q REAL
        );

        CREATE TABLE IF NOT EXISTS sequence_index (
            seqid  TEXT PRIMARY KEY,
            fileid TEXT
        );

        CREATE TABLE IF NOT EXISTS locus_index (
            seqid     TEXT,
            locus_tag TEXT PRIMARY KEY
        );
        CREATE INDEX IF NOT EXISTS idx_locus_seqid ON locus_index(seqid);

        CREATE TABLE IF NOT EXISTS prokka_annotations (
            locus_tag TEXT PRIMARY KEY,
            ftype     TEXT,
            length_bp INTEGER,
            gene      TEXT,
            ec_number TEXT,
            cog       TEXT,
            product   TEXT
        );

        CREATE TABLE IF NOT EXISTS read_contig_map (
            read_id   TEXT,
            contig_id TEXT PRIMARY KEY,
            fileid    TEXT
        );
        CREATE INDEX IF NOT EXISTS idx_rcm_read_id ON read_contig_map(read_id);

        CREATE TABLE IF NOT EXISTS mapping (
            reference    TEXT,
            qname        TEXT,
            flag         INTEGER,
            rname        TEXT,
            pos          INTEGER,
            mapq         INTEGER,
            cigar        TEXT,
            nm           INTEGER,
            as_score     INTEGER,
            de           REAL,
            identity_pct REAL,
            aligned_len  INTEGER,
            PRIMARY KEY (reference, qname, rname, pos, flag)
        );
        CREATE INDEX IF NOT EXISTS idx_mapping_ref ON mapping(reference);

        CREATE TABLE IF NOT EXISTS protein_hits (
            db       TEXT,
            chunk    TEXT,
            gene_id  TEXT,
            target   TEXT,
            evalue   REAL,
            score    REAL,
            pident   REAL,
            qcov     REAL,
            scov     REAL
        );
        CREATE INDEX IF NOT EXISTS idx_protein_hits_db_chunk ON protein_hits(db, chunk);

        CREATE TABLE IF NOT EXISTS protein_db_annot (
            db         TEXT,
            target     TEXT,
            gene       TEXT,
            category   TEXT,
            pathway    TEXT,
            subpathway TEXT,
            PRIMARY KEY (db, target)
        );

        CREATE TABLE IF NOT EXISTS protein_db_searches (
            db         TEXT,
            chunk      TEXT,
            n_proteins INTEGER,
            n_hits     INTEGER,
            params     TEXT,
            PRIMARY KEY (db, chunk)
        );

        CREATE TABLE IF NOT EXISTS chunks (
            barcode             TEXT,
            chunk_id            TEXT,
            flowcell            TEXT,
            n_reads             INTEGER,
            total_bases         INTEGER,
            n_classified        INTEGER,
            n_sketch_classified INTEGER,
            n_genes             INTEGER,
            n_mappings          INTEGER,
            n_protein_hits      INTEGER,
            PRIMARY KEY (barcode, chunk_id)
        );

        CREATE TABLE IF NOT EXISTS chunk_file_stats (
            barcode             TEXT,
            chunk_id            TEXT,
            source_kind         TEXT,
            filename            TEXT,
            flowcell            TEXT,
            n_reads             INTEGER,
            total_bases         INTEGER,
            n_classified        INTEGER,
            n_sketch_classified INTEGER,
            n_genes             INTEGER,
            n_mappings          INTEGER,
            PRIMARY KEY (barcode, chunk_id, source_kind, filename)
        );",
    )?;

    // Ensure stamp columns exist on databases created with minimal import_log schemas.
    let log_cols = db.table_columns("import_log");
    for col in ["file_size", "mtime_secs", "mtime_nanos"] {
        if !log_cols.iter().any(|c| c == col) {
            db.exec(&format!("ALTER TABLE import_log ADD COLUMN {col} INTEGER"))?;
        }
    }
    Ok(())
}

pub fn ensure_tetra_table(db: &SqliteDb, cols: &[String]) -> Result<(), String> {
    if cols.is_empty() {
        return Ok(());
    }
    let mut sql = String::from("CREATE TABLE IF NOT EXISTS tetra_data (");
    for (i, c) in cols.iter().enumerate() {
        if i > 0 {
            sql.push_str(", ");
        }
        let escaped = c.replace('"', "\"\"");
        if i == 0 {
            sql.push_str(&format!("\"{}\" TEXT PRIMARY KEY", escaped));
        } else {
            sql.push_str(&format!("\"{}\" REAL", escaped));
        }
    }
    sql.push(')');
    db.exec(&sql)
}
