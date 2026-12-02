// Copyright 2026 Google LLC.
//
// Redistribution and use in source and binary forms, with or without
// modification, are permitted provided that the following conditions
// are met:
//
// 1. Redistributions of source code must retain the above copyright notice, this list of conditions
//    and the following disclaimer.
//
// 2. Redistributions in binary form must reproduce the above copyright notice, this list of
//    conditions and the following disclaimer in the documentation and/or other materials provided
//    with the distribution.
//
// 3. Neither the name of the copyright holder nor the names of its contributors may be used to
//    endorse or promote products derived from this software without specific prior written
//    permission.
//
// THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
// AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
// IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
// ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
// LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
// CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
// SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
// INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
// CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
// ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
// POSSIBILITY OF SUCH DAMAGE.

use gbz::{FullPathName, GENERIC_SAMPLE};
use gbz_base::{AlignmentMode, DistanceMode, GBZBase, GraphInterface, Subgraph, SubgraphQuery};
use std::collections::HashSet;
use std::ffi::{CStr, CString, OsStr};
use std::os::raw::{c_char, c_void};
use std::os::unix::ffi::OsStrExt;
use std::path::Path;

#[cfg(test)]
#[derive(Debug, Clone)]
pub struct HaplotypeRead {
    pub name: String,
    pub contig: String,
    pub start: usize,
    pub bases: String,
    pub cigar: String,
}

/// A query session for an on-disk GBZ-base SQLite database.
///
/// Holds the underlying database connection (`db_ptr`) and persistent prepared SQLite
/// statements (`interface`) to eliminate per-query statement compilation overhead.
///
/// Moving `GbzBaseSession` (or a `Box<GbzBaseSession>`) only moves the pointer `db_ptr`
/// on the stack/struct and never moves the heap-allocated `GBZBase` pointee.
/// `db_ptr` is stored as a raw pointer created via `Box::into_raw` rather than `Box<GBZBase>`
/// so that moving or mutably borrowing `GbzBaseSession` does not assert `Box` `Unique`
/// (`noalias`) provenance over the `GBZBase` allocation while `interface` holds a shared
/// borrow of it. Furthermore, `db_ptr: *mut GBZBase` makes `GbzBaseSession` unconditionally
/// `!Send` and `!Sync`. Destruction order (`interface` before `db_ptr`) is enforced in `Drop`.
pub struct GbzBaseSession {
    // Safety invariant: borrows the heap-allocated `GBZBase` pointed to by `db_ptr`.
    // Wrapped in `ManuallyDrop` so that `Drop for GbzBaseSession` finalizes all prepared
    // SQLite statements (`sqlite3_finalize`) strictly before `db_ptr` is reclaimed and
    // closed (`sqlite3_close`).
    interface: std::mem::ManuallyDrop<GraphInterface<'static>>,
    // Safety invariant: non-null, properly aligned pointer to a `GBZBase` allocated by
    // `Box::into_raw(Box::new(..))`. The pointee is never moved, mutated, or mutably
    // aliased for the lifetime of this session, and is freed exactly once in `Drop`
    // after `interface` has been dropped.
    db_ptr: *mut GBZBase,
    // Set to `true` prior to stepping SQLite statements and cleared on normal return.
    // If a panic unwinds mid-query and is caught at the FFI boundary, subsequent
    // queries on this session fail fast rather than observing partially-stepped state.
    poisoned: bool,
    // Total haplotype and sample counts cached from the immutable database header at open time.
    total_haplotypes: usize,
    total_samples: usize,
}

impl Drop for GbzBaseSession {
    fn drop(&mut self) {
        // SAFETY: `interface` borrows from `*self.db_ptr` and is dropped first
        // (`sqlite3_finalize` on all prepared statements) while the SQLite connection
        // is still open, before `self.db_ptr` is reclaimed via `Box::from_raw` and
        // dropped (`sqlite3_close`). Neither field is accessed again after `drop`.
        unsafe {
            std::mem::ManuallyDrop::drop(&mut self.interface);
            drop(Box::from_raw(self.db_ptr));
        }
    }
}

/// Query status codes mirroring gbz_base_c_api.h.
pub const STATUS_OK: i32 = 0;
pub const STATUS_NOT_FOUND: i32 = 1;
pub const STATUS_FAILED: i32 = 2;

/// Why a query did not return haplotype walks.
#[derive(Debug)]
pub enum QueryError {
    /// The graph holds no paths for the requested sample.
    NotFound(String),
    /// The database or graph could not be read.
    Failed(String),
}

impl QueryError {
    fn failed<E: std::fmt::Display>(e: E) -> Self {
        QueryError::Failed(e.to_string())
    }

    pub fn message(&self) -> &str {
        match self {
            QueryError::NotFound(m) | QueryError::Failed(m) => m,
        }
    }

    pub fn status_code(&self) -> i32 {
        match self {
            QueryError::NotFound(_) => STATUS_NOT_FOUND,
            QueryError::Failed(_) => STATUS_FAILED,
        }
    }
}

impl GbzBaseSession {
    /// Opens a GBZ-base SQLite database in immutable, read-only mode with persistent prepared
    /// statements.
    ///
    /// # Invariants
    /// Uses SQLite `immutable=1`, which disables locking and change-counter validation.
    /// The underlying `.gbz.db` file must never be modified in place while a session is open
    /// (`make_examples_core.py` writes to a temporary `.tmp.<pid>` file and atomically renames).
    ///
    /// # Arguments
    /// * `db_path`: Filesystem path to the `.gbz.db` SQLite database file.
    ///
    /// # Returns
    /// An open [`GbzBaseSession`] instance or an error string.
    pub fn open(db_path: &Path) -> Result<Self, String> {
        let db = if let Some(path_str) = db_path.to_str().filter(|s| !s.is_empty()) {
            let uri = if path_str.starts_with("file:") {
                path_str.to_string()
            } else {
                let escaped = path_str
                    .replace('%', "%25")
                    .replace('?', "%3f")
                    .replace('#', "%23");
                format!("file:{escaped}?immutable=1")
            };
            GBZBase::open(Path::new(&uri)).or_else(|uri_err| {
                eprintln!(
                    "WARNING: GBZBase URI open failed for '{uri}' ({uri_err}); falling back to direct path open."
                );
                GBZBase::open(db_path)
            })
        } else {
            GBZBase::open(db_path)
        }
        .map(Box::new)
        .map_err(|e| e.to_string())?;

        // Set mmap_size to 8 GiB to memory-map the entire database (production hprc_v2.1
        // .gbz.db files are ~6.2 GiB, allowing OS kernel page cache deduplication across
        // parallel processes), and reduce SQLite userspace page cache to 32 MB per process
        // (saving ~21.5 GB RAM across 96 processes on n2-standard-96).
        if let Err(e) = db.execute_pragma(
            "PRAGMA mmap_size = 8589934592; PRAGMA cache_size = -32768; PRAGMA query_only = 1; PRAGMA temp_store = MEMORY;",
        ) {
            eprintln!("WARNING: Failed to apply SQLite pragmas on GBZ-base session: {e}");
        }
        struct DbPtrGuard(*mut GBZBase);
        impl Drop for DbPtrGuard {
            fn drop(&mut self) {
                // SAFETY: `self.0` was allocated by `Box::into_raw` below and is only
                // dropped here if `GraphInterface::new` returns `Err` or unwinds before
                // ownership is transferred to `GbzBaseSession` via `ManuallyDrop::new`.
                unsafe {
                    drop(Box::from_raw(self.0));
                }
            }
        }

        let total_haplotypes = db.haplotypes();
        let total_samples = db.samples();
        let db_ptr: *mut GBZBase = Box::into_raw(db);
        let guard = DbPtrGuard(db_ptr);
        // SAFETY: `db_ptr` was allocated by `Box::into_raw` above, is non-null and aligned,
        // and its heap pointee is never moved or mutably aliased while `interface` is alive.
        // Moving `GbzBaseSession` only moves `db_ptr` and not the `GBZBase` allocation.
        // If `GraphInterface::new` fails or panics, `guard` drops `db_ptr`; otherwise `guard`
        // is disarmed via `ManuallyDrop` and `GbzBaseSession::drop` drops `interface` before
        // reclaiming `db_ptr`.
        let db_ref: &'static GBZBase = unsafe { &*db_ptr };
        let interface =
            std::mem::ManuallyDrop::new(GraphInterface::new(db_ref).map_err(|e| e.to_string())?);
        let _ = std::mem::ManuallyDrop::new(guard);
        Ok(Self { interface, db_ptr, poisoned: false, total_haplotypes, total_samples })
    }

    /// Constructs a `.gbz.db` SQLite database from a `.gbz` file.
    ///
    /// # Arguments
    /// * `gbz_path`: Filesystem path to the source `.gbz` file.
    /// * `db_path`: Filesystem path to the destination `.gbz.db` file.
    pub fn construct_from_gbz(gbz_path: &Path, db_path: &Path) -> Result<(), String> {
        GBZBase::create_from_files(gbz_path, None, db_path).map_err(|e| e.to_string())
    }

    /// Counts `(reference_samples, reference_haplotypes)` to exclude for `sample`.
    ///
    /// Excludes the union of `gbwt_reference_samples` in the `Tags` table, the
    /// generic reference sample (`_gbwt_ref`), and `sample` (when non-empty),
    /// counting distinct haplotypes recorded in the `Paths` table for each
    /// present reference sample.
    ///
    /// # Arguments
    /// * `sample`: Reference sample name to exclude (or `""`).
    fn reference_counts(&mut self, sample: &str) -> Result<(usize, usize), QueryError> {
        if self.poisoned {
            return Err(QueryError::Failed(
                "GBZ-base session was poisoned by a previous panic".to_string(),
            ));
        }
        self.poisoned = true;
        let result = (|| {
            let tag = self
                .interface
                .get_gbwt_tag(gbz::REFERENCE_SAMPLES_KEY)
                .map_err(QueryError::failed)?;
            let mut names: HashSet<&str> =
                tag.as_deref().unwrap_or("").split_whitespace().collect();
            names.insert(GENERIC_SAMPLE);
            if !sample.is_empty() {
                names.insert(sample);
            }
            let (mut ref_samples, mut ref_haplotypes) = (0usize, 0usize);
            for name in names {
                let paths = self.interface.paths_for_sample(name).map_err(QueryError::failed)?;
                if !paths.is_empty() {
                    ref_samples += 1;
                    ref_haplotypes +=
                        paths.iter().map(|p| p.name.haplotype).collect::<HashSet<_>>().len();
                }
            }
            Ok((ref_samples, ref_haplotypes))
        })();
        self.poisoned = false;
        result
    }

    /// Returns the number of non-reference haplotypes in the database (excluding reference
    /// samples and `sample`).
    ///
    /// # Arguments
    /// * `sample`: Reference sample name to exclude (e.g. `"GRCh38"`).
    pub fn num_haplotypes(&mut self, sample: &str) -> Result<usize, QueryError> {
        let (_, ref_haplotypes) = self.reference_counts(sample)?;
        Ok(self.total_haplotypes.saturating_sub(ref_haplotypes))
    }

    /// Returns the number of non-reference samples in the database (excluding reference
    /// samples and `sample`).
    ///
    /// # Arguments
    /// * `sample`: Reference sample name to exclude (e.g. `"GRCh38"`).
    pub fn num_samples(&mut self, sample: &str) -> Result<usize, QueryError> {
        let (ref_samples, _) = self.reference_counts(sample)?;
        Ok(self.total_samples.saturating_sub(ref_samples))
    }

    /// Works out why reading a subgraph failed.
    ///
    /// Returns `Ok(())` when the graph simply has no such contig, which callers
    /// report as an empty result, and an error otherwise.
    fn classify_failure(
        interface: &mut GraphInterface<'_>,
        sample: &str,
        contig: &str,
        e: impl std::fmt::Display,
    ) -> Result<(), QueryError> {
        let sample_key = if sample.is_empty() { GENERIC_SAMPLE } else { sample };
        let paths = interface.paths_for_sample(sample_key).map_err(QueryError::failed)?;
        if paths.is_empty() {
            let msg = if sample.is_empty() {
                "the graph has no generic reference paths".to_string()
            } else {
                format!("the graph has no paths for sample '{sample}'")
            };
            return Err(QueryError::NotFound(msg));
        }
        if paths.iter().any(|p| p.name.contig == contig) {
            return Err(QueryError::failed(e));
        }
        Ok(())
    }

    /// Extracts aligned haplotype walks and reference start position for `[start, end)`.
    ///
    /// A contig that the graph does not contain yields an empty result rather than
    /// an error, since callers legitimately query contigs that are absent from the
    /// pangenome. A sample that the graph does not contain is an error, because it
    /// almost always means a misspelled sample name that would otherwise silently
    /// disable pangenome support everywhere.
    fn extract_walks(
        &mut self,
        sample: &str,
        contig: &str,
        start: usize,
        end: usize,
        context: usize,
    ) -> Result<(usize, Vec<gbz_base::HaplotypeWalk>), QueryError> {
        if self.poisoned {
            return Err(QueryError::Failed(
                "GBZ-base session was poisoned by a previous panic".to_string(),
            ));
        }
        if end < start {
            return Err(QueryError::Failed(format!(
                "invalid query interval: start ({start}) > end ({end})"
            )));
        }
        self.poisoned = true;
        let path_name = if sample.is_empty() {
            FullPathName::generic(contig)
        } else {
            FullPathName::reference(sample, contig)
        };

        // Matches the deleted legacy `nucleus::GbzReader` (which current models were
        // trained on). Its C++ gbwtgraph implemented `SubgraphQuery::path_interval`
        // as `path_offset` at the midpoint (`offset = from + (to - from) / 2` with
        // radius `context`), `DistanceMode::Node` matched its node-based Dijkstra
        // cutoff, and `AlignmentMode::Unweighted` matched `gbwtgraph::align_paths`. See
        // https://github.com/jltsiren/gbwtgraph/blob/b5bc82b168cb20c28b7363e3e10a17b06536849f/src/subgraph.cpp
        let midpoint = start + (end - start) / 2;
        let query = SubgraphQuery::path_offset(&path_name, midpoint)
            .with_context(context)
            .with_distance_mode(DistanceMode::Node)
            .with_alignment_mode(AlignmentMode::Unweighted)
            .with_limit(None);

        let mut subgraph = Subgraph::new();
        if let Err(e) = subgraph.from_db(&mut self.interface, &query) {
            let classify_res = Self::classify_failure(&mut self.interface, sample, contig, e);
            self.poisoned = false;
            classify_res?;
            return Ok((0, Vec::new()));
        }

        let walks = subgraph.extract_haplotype_walks(true);
        self.poisoned = false;
        if walks.is_empty() {
            return Ok((0, Vec::new()));
        }
        let ref_start =
            walks.first().filter(|w| w.is_reference).map(|w| w.name.fragment).ok_or_else(|| {
                QueryError::Failed("extracted subgraph is missing reference walk".to_string())
            })?;
        Ok((ref_start, walks))
    }

    /// Returns the haplotype walks overlapping `start..end` on `contig`.
    #[cfg(test)]
    pub fn query(
        &mut self,
        sample: &str,
        contig: &str,
        start: usize,
        end: usize,
        context: usize,
    ) -> Result<Vec<HaplotypeRead>, QueryError> {
        let (ref_start, walks) = self.extract_walks(sample, contig, start, end, context)?;
        let mut reads: Vec<HaplotypeRead> = Vec::with_capacity(walks.len());
        for walk in walks {
            if !walk.is_reference {
                reads.push(HaplotypeRead {
                    name: format!("haplotype_{}", walk.name.haplotype),
                    contig: walk.name.contig,
                    start: ref_start,
                    bases: String::from_utf8_lossy(&walk.sequence).into_owned(),
                    cigar: walk
                        .cigar
                        .as_deref()
                        .map_or_else(String::new, gbz_base::CigarOp::cigar_string),
                });
            }
        }
        Ok(reads)
    }

    /// Queries the pangenome graph and returns packed binary haplotype walks in a single
    /// allocation.
    ///
    /// Note: Interior pointers (`reads`, `bases`, `cigar_ops`, `contig`) are populated in
    /// [`PackedPayload::into_raw_result`] after `Box::into_raw` so that moving the arena `Vec`s
    /// into `PackedPayload` never invalidates derived pointers under Stacked/Tree Borrows.
    fn query_packed(
        &mut self,
        sample: &str,
        contig: &str,
        start: usize,
        end: usize,
        context: usize,
    ) -> Result<Box<PackedPayload>, QueryError> {
        let (ref_start, walks) = self.extract_walks(sample, contig, start, end, context)?;
        let contig_cstr = CString::new(contig).unwrap_or_default();
        let contig_len = contig_cstr.as_bytes().len();

        let mut bases_arena: Vec<u8> = Vec::new();
        let mut cigar_arena: Vec<CGbzCigarOp> = Vec::new();
        let mut reads: Vec<CGbzHaplotypePacked> = Vec::with_capacity(walks.len());

        for walk in walks {
            if walk.is_reference {
                continue;
            }
            let bases_len = walk.sequence.len();
            bases_arena.extend_from_slice(&walk.sequence);

            let cigar_start = cigar_arena.len();
            for op in walk.cigar.unwrap_or_default() {
                cigar_arena.push(CGbzCigarOp { len: op.len as u32, op: op.op });
            }
            let num_cigar_ops = cigar_arena.len() - cigar_start;

            reads.push(CGbzHaplotypePacked {
                haplotype_id: walk.name.haplotype as u32,
                start: ref_start,
                bases: std::ptr::null(),
                bases_len,
                cigar_ops: std::ptr::null(),
                num_cigar_ops,
            });
        }

        Ok(Box::new(PackedPayload {
            _contig_cstr: contig_cstr,
            _bases_arena: bases_arena,
            _cigar_arena: cigar_arena,
            _reads: reads,
            _error_cstr: CString::default(),
            result: CGbzQueryResultPacked {
                contig: std::ptr::null(),
                contig_len,
                reads: std::ptr::null(),
                num_reads: 0,
                status: STATUS_OK,
                internal_handle: std::ptr::null_mut(),
                error: std::ptr::null(),
            },
        }))
    }
}
// -----------------------------------------------------------------------------
// C-ABI FFI Layer
// -----------------------------------------------------------------------------

/// Interprets C string bytes as a filesystem path.
///
/// Unix paths are arbitrary byte sequences, so going through `str` would corrupt
/// any path that is not valid UTF-8.
fn c_path(bytes: &[u8]) -> &Path {
    Path::new(OsStr::from_bytes(bytes))
}

/// Constructs an indexed SQLite database from an input GBZ file.
///
/// Returns true on success, or false on failure or if arguments are null.
///
/// # Safety
///
/// The caller must ensure that:
/// * `gbz_path` and `db_path` are null, or point to valid, null-terminated C strings that remain
///   live and immutable for the duration of the call.
// SAFETY: This symbol is globally unique in the final linked artifact, matches
// the C ABI declaration in `gbz_base_c_api.h`, and does not collide with other symbols.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gbz_base_construct(
    gbz_path: *const c_char,
    db_path: *const c_char,
) -> bool {
    std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        if gbz_path.is_null() || db_path.is_null() {
            return false;
        }
        // SAFETY: Pointers are verified non-null and guaranteed by caller
        // safety contract to point to valid, null-terminated C strings.
        let (gbz_bytes, db_bytes) =
            unsafe { (CStr::from_ptr(gbz_path).to_bytes(), CStr::from_ptr(db_path).to_bytes()) };
        match GbzBaseSession::construct_from_gbz(c_path(gbz_bytes), c_path(db_bytes)) {
            Ok(()) => true,
            Err(e) => {
                eprintln!("ERROR: Failed to construct GBZ-base database: {e}");
                false
            }
        }
    }))
    .unwrap_or(false)
}

/// Opens a GBZ-base SQLite database session.
///
/// Returns an owned pointer to `GbzBaseSession` that must be closed with
/// `gbz_base_close`, or null on failure or if `db_path` is null.
///
/// # Safety
///
/// The caller must ensure that:
/// * `db_path` is null, or points to a valid, null-terminated C string that remains live and
///   immutable for the duration of the call.
// SAFETY: This symbol is globally unique in the final linked artifact, matches
// the C ABI declaration in `gbz_base_c_api.h`, and does not collide with other symbols.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gbz_base_open(db_path: *const c_char) -> *mut GbzBaseSession {
    std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        if db_path.is_null() {
            return std::ptr::null_mut();
        }
        // SAFETY: db_path is verified non-null and guaranteed by caller
        // safety contract to point to a valid, null-terminated C string.
        let path_bytes = unsafe { CStr::from_ptr(db_path) }.to_bytes();
        match GbzBaseSession::open(c_path(path_bytes)) {
            Ok(session) => Box::into_raw(Box::new(session)),
            Err(e) => {
                eprintln!("ERROR: Failed to open GBZ-base session: {e}");
                std::ptr::null_mut()
            }
        }
    }))
    .unwrap_or(std::ptr::null_mut())
}

/// Closes a GbzBaseSession, releasing associated resources.
///
/// # Safety
///
/// The caller must ensure that:
/// * `session` is null, or points to a valid `GbzBaseSession` created by `gbz_base_open` that has
///   not been previously closed or freed.
/// * Exclusive ownership of `session` is maintained: no other call (across threads or via
///   same-thread re-entrancy) concurrently accesses, mutates, or closes `session`.
// SAFETY: This symbol is globally unique in the final linked artifact, matches
// the C ABI declaration in `gbz_base_c_api.h`, and does not collide with other symbols.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gbz_base_close(session: *mut GbzBaseSession) {
    let _ = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        if !session.is_null() {
            // SAFETY: session is verified non-null and guaranteed by caller
            // safety contract to have been allocated by gbz_base_open via
            // Box::into_raw, not previously freed, and accessed exclusively.
            unsafe {
                drop(Box::from_raw(session));
            }
        }
    }));
}

// Note: DeepVariant is exported to open-source (`google/deepvariant`) where this crate
// is built as a standalone `staticlib` via `cargo build` (`Cargo.toml`) without Crubit.
// Compile-time size, alignment, and field-offset assertions here and in `gbz_base_c_api.h`
// (plus the Crubit-backed `c_api_layout_skew_test`) guard against layout skew.
#[repr(C)]
pub struct CGbzCigarOp {
    pub len: u32,
    pub op: u8,
}

#[repr(C)]
pub struct CGbzHaplotypePacked {
    pub haplotype_id: u32,
    pub start: usize,
    pub bases: *const u8,
    pub bases_len: usize,
    pub cigar_ops: *const CGbzCigarOp,
    pub num_cigar_ops: usize,
}

#[repr(C)]
pub struct CGbzQueryResultPacked {
    pub contig: *const c_char,
    pub contig_len: usize,
    pub reads: *const CGbzHaplotypePacked,
    pub num_reads: usize,
    pub status: i32,
    pub internal_handle: *mut c_void,
    /// NULL on success, otherwise why the query failed.
    pub error: *const c_char,
}

const _: () = {
    let w = std::mem::size_of::<usize>();

    assert!(std::mem::size_of::<CGbzCigarOp>() == 8);
    assert!(std::mem::align_of::<CGbzCigarOp>() == 4);
    assert!(std::mem::offset_of!(CGbzCigarOp, len) == 0);
    assert!(std::mem::offset_of!(CGbzCigarOp, op) == 4);

    assert!(std::mem::size_of::<CGbzHaplotypePacked>() == 6 * w);
    assert!(std::mem::align_of::<CGbzHaplotypePacked>() == w);
    assert!(std::mem::offset_of!(CGbzHaplotypePacked, haplotype_id) == 0);
    assert!(std::mem::offset_of!(CGbzHaplotypePacked, start) == w);
    assert!(std::mem::offset_of!(CGbzHaplotypePacked, bases) == 2 * w);
    assert!(std::mem::offset_of!(CGbzHaplotypePacked, bases_len) == 3 * w);
    assert!(std::mem::offset_of!(CGbzHaplotypePacked, cigar_ops) == 4 * w);
    assert!(std::mem::offset_of!(CGbzHaplotypePacked, num_cigar_ops) == 5 * w);

    assert!(std::mem::size_of::<CGbzQueryResultPacked>() == 7 * w);
    assert!(std::mem::align_of::<CGbzQueryResultPacked>() == w);
    assert!(std::mem::offset_of!(CGbzQueryResultPacked, contig) == 0);
    assert!(std::mem::offset_of!(CGbzQueryResultPacked, contig_len) == w);
    assert!(std::mem::offset_of!(CGbzQueryResultPacked, reads) == 2 * w);
    assert!(std::mem::offset_of!(CGbzQueryResultPacked, num_reads) == 3 * w);
    assert!(std::mem::offset_of!(CGbzQueryResultPacked, status) == 4 * w);
    assert!(std::mem::offset_of!(CGbzQueryResultPacked, internal_handle) == 5 * w);
    assert!(std::mem::offset_of!(CGbzQueryResultPacked, error) == 6 * w);
};

struct PackedPayload {
    // Safety invariant: backing CString for `result.contig`; never mutated or
    // reallocated after `into_raw_result`.
    _contig_cstr: CString,
    // Safety invariant: backing byte arena for `CGbzHaplotypePacked::bases`;
    // never mutated or reallocated after `into_raw_result`.
    _bases_arena: Vec<u8>,
    // Safety invariant: backing arena for `CGbzHaplotypePacked::cigar_ops`;
    // never mutated or reallocated after `into_raw_result`.
    _cigar_arena: Vec<CGbzCigarOp>,
    // Safety invariant: backing slice for `result.reads`; never reallocated
    // after `into_raw_result`.
    _reads: Vec<CGbzHaplotypePacked>,
    // Safety invariant: backing CString for `result.error`; never mutated or
    // reallocated after `into_raw_result`.
    _error_cstr: CString,
    // Safety invariant: `result.internal_handle` stores the enclosing
    // `Box::into_raw(self)` pointer and is reclaimed by `gbz_base_free_result_packed`.
    result: CGbzQueryResultPacked,
}

impl PackedPayload {
    /// Wraps a failure in a payload so the caller frees it the same way it
    /// frees a successful result.
    fn from_error(err: &QueryError) -> Box<Self> {
        Box::new(PackedPayload {
            _contig_cstr: CString::default(),
            _bases_arena: Vec::new(),
            _cigar_arena: Vec::new(),
            _reads: Vec::new(),
            _error_cstr: CString::new(err.message()).unwrap_or_default(),
            result: CGbzQueryResultPacked {
                contig: std::ptr::null(),
                contig_len: 0,
                reads: std::ptr::null(),
                num_reads: 0,
                status: err.status_code(),
                internal_handle: std::ptr::null_mut(),
                error: std::ptr::null(),
            },
        })
    }

    /// Consumes the `Box<PackedPayload>` into a raw C pointer to its inner
    /// `CGbzQueryResultPacked` after wiring up all interior arena pointers and
    /// `internal_handle` through raw-pointer place projections from `Box::into_raw`.
    fn into_raw_result(self: Box<Self>) -> *mut CGbzQueryResultPacked {
        let ptr = Box::into_raw(self);
        // SAFETY: `ptr` was produced by `Box::into_raw(self)` above and uniquely owns
        // the heap-allocated `PackedPayload`. All interior pointers (`bases`, `cigar_ops`,
        // `contig`, `reads`, `error`, `internal_handle`) are derived after `Box::into_raw`
        // through raw-pointer place projections without creating an outer `&mut PackedPayload`
        // reborrow that would pop their provenance tags.
        unsafe {
            let mut current_bases_offset = 0usize;
            let mut current_cigar_offset = 0usize;
            let bases_ptr = (*ptr)._bases_arena.as_ptr();
            let cigar_ptr = (*ptr)._cigar_arena.as_ptr();
            for r in (*ptr)._reads.iter_mut() {
                r.bases = if r.bases_len == 0 {
                    std::ptr::null()
                } else {
                    bases_ptr.add(current_bases_offset)
                };
                r.cigar_ops = if r.num_cigar_ops == 0 {
                    std::ptr::null()
                } else {
                    cigar_ptr.add(current_cigar_offset)
                };
                current_bases_offset += r.bases_len;
                current_cigar_offset += r.num_cigar_ops;
            }

            (*ptr).result.contig = (*ptr)._contig_cstr.as_ptr();
            (*ptr).result.reads =
                if (*ptr)._reads.is_empty() { std::ptr::null() } else { (*ptr)._reads.as_ptr() };
            (*ptr).result.num_reads = (*ptr)._reads.len();
            (*ptr).result.error = if (*ptr).result.status == STATUS_OK {
                std::ptr::null()
            } else {
                (*ptr)._error_cstr.as_ptr()
            };
            (*ptr).result.internal_handle = ptr.cast::<c_void>();
            std::ptr::addr_of_mut!((*ptr).result)
        }
    }
}

/// Queries the database and returns a packed query result.
///
/// Returns a heap-allocated `CGbzQueryResultPacked` that must be freed with
/// `gbz_base_free_result_packed`, or null if arguments are invalid or on panic.
///
/// # Safety
///
/// The caller must ensure that:
/// * `session` is null, or points to a valid, live `GbzBaseSession` allocated by `gbz_base_open`
///   that has not been closed or freed.
/// * Exclusive access to `session` is maintained: no other call (across threads or via same-thread
///   re-entrancy) concurrently accesses, mutates, or closes `session`. SQLite connections are
///   opened without internal mutexes.
/// * `contig` is null, or points to a valid, null-terminated C string whose memory remains live and
///   immutable for the duration of the call.
/// * `sample` is null, or points to a valid, null-terminated C string whose memory remains live and
///   immutable for the duration of the call.
/// * None of the pointers inside the returned `CGbzQueryResultPacked` (`contig`, `reads`, `bases`,
///   `cigar_ops`, `error`) are dereferenced after calling `gbz_base_free_result_packed`, as they
///   borrow from the payload allocation.
// SAFETY: This symbol is globally unique in the final linked artifact, matches
// the C ABI declaration in `gbz_base_c_api.h`, and does not collide with other symbols.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gbz_base_query_packed(
    session: *mut GbzBaseSession,
    sample: *const c_char,
    contig: *const c_char,
    start: usize,
    end: usize,
    context: usize,
) -> *mut CGbzQueryResultPacked {
    // AssertUnwindSafe is sound because any panic during a query leaves
    // `session.poisoned == true`, causing subsequent queries on the session to fail fast.
    std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        if session.is_null() || contig.is_null() {
            return std::ptr::null_mut();
        }
        // SAFETY: session is verified non-null and guaranteed by caller safety
        // contract to be valid, live, and not accessed concurrently.
        let session = unsafe { &mut *session };
        let sample_str = if sample.is_null() {
            ""
        } else {
            // SAFETY: sample is non-null and guaranteed by caller safety
            // contract to point to a valid, null-terminated C string.
            unsafe { CStr::from_ptr(sample) }.to_str().unwrap_or("")
        };
        // SAFETY: contig is non-null and guaranteed by caller safety contract
        // to point to a valid, null-terminated C string.
        let contig_str = unsafe { CStr::from_ptr(contig) }.to_str().unwrap_or("");

        let payload = match session.query_packed(sample_str, contig_str, start, end, context) {
            Ok(payload) => payload,
            Err(e) => PackedPayload::from_error(&e),
        };
        payload.into_raw_result()
    }))
    .unwrap_or(std::ptr::null_mut())
}

/// Frees the packed query result allocated by `gbz_base_query_packed`.
///
/// # Safety
///
/// The caller must ensure that:
/// * `result` is null, or points to a valid `CGbzQueryResultPacked` returned by
///   `gbz_base_query_packed` that has not been previously freed.
/// * `(*result).internal_handle` has not been modified or replaced.
/// * Neither `result` nor any of its inner pointers (`contig`, `reads`, `bases`, `cigar_ops`,
///   `error`) are dereferenced after calling `gbz_base_free_result_packed`.
// SAFETY: This symbol is globally unique in the final linked artifact, matches
// the C ABI declaration in `gbz_base_c_api.h`, and does not collide with other symbols.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gbz_base_free_result_packed(result: *mut CGbzQueryResultPacked) {
    let _ = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        if result.is_null() {
            return;
        }
        // SAFETY: `result` is non-null and guaranteed by the caller safety contract
        // to be a valid pointer from `gbz_base_query_packed` whose `internal_handle`
        // was created by `Box::into_raw` in `PackedPayload::into_raw_result` and has
        // not been modified or freed. Note that `result` points to a field inside
        // `*handle`, so `result` must not be dereferenced after `Box::from_raw(handle)`.
        unsafe {
            let handle = (*result).internal_handle as *mut PackedPayload;
            if !handle.is_null() {
                drop(Box::from_raw(handle));
            }
        }
    }));
}

/// Returns the number of non-reference haplotypes in `session` (excluding reference samples and
/// `sample`), or `-1` on invalid arguments, query error, or panic.
///
/// # Safety
///
/// The caller must ensure that:
/// * `session` is null, or points to a valid, live `GbzBaseSession` allocated by `gbz_base_open`
///   that has not been closed or freed.
/// * Exclusive access to `session` is maintained (no concurrent access across threads or via
///   re-entrancy).
/// * `sample` is null, or points to a valid, null-terminated C string that remains live and
///   immutable for the duration of the call.
// SAFETY: This symbol is globally unique in the final linked artifact, matches
// the C ABI declaration in `gbz_base_c_api.h`, and does not collide with other symbols.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gbz_base_num_haplotypes(
    session: *mut GbzBaseSession,
    sample: *const c_char,
) -> i64 {
    std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        if session.is_null() {
            return -1;
        }
        // SAFETY: `session` is verified non-null and guaranteed by the caller safety contract
        // to be valid, live, and accessed exclusively.
        let session = unsafe { &mut *session };
        let sample_str = if sample.is_null() {
            ""
        } else {
            // SAFETY: `sample` is verified non-null and guaranteed by the caller safety contract
            // to point to a valid, null-terminated C string.
            let Ok(s) = unsafe { CStr::from_ptr(sample) }.to_str() else {
                return -1;
            };
            s
        };
        session.num_haplotypes(sample_str).ok().and_then(|n| i64::try_from(n).ok()).unwrap_or(-1)
    }))
    .unwrap_or(-1)
}

/// Returns the number of non-reference samples in `session` (excluding reference samples and
/// `sample`), or `-1` on invalid arguments, query error, or panic.
///
/// # Safety
///
/// The caller must ensure that:
/// * `session` is null, or points to a valid, live `GbzBaseSession` allocated by `gbz_base_open`
///   that has not been closed or freed.
/// * Exclusive access to `session` is maintained (no concurrent access across threads or via
///   re-entrancy).
/// * `sample` is null, or points to a valid, null-terminated C string that remains live and
///   immutable for the duration of the call.
// SAFETY: This symbol is globally unique in the final linked artifact, matches
// the C ABI declaration in `gbz_base_c_api.h`, and does not collide with other symbols.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gbz_base_num_samples(
    session: *mut GbzBaseSession,
    sample: *const c_char,
) -> i64 {
    std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        if session.is_null() {
            return -1;
        }
        // SAFETY: `session` is verified non-null and guaranteed by the caller safety contract
        // to be valid, live, and accessed exclusively.
        let session = unsafe { &mut *session };
        let sample_str = if sample.is_null() {
            ""
        } else {
            // SAFETY: `sample` is verified non-null and guaranteed by the caller safety contract
            // to point to a valid, null-terminated C string.
            let Ok(s) = unsafe { CStr::from_ptr(sample) }.to_str() else {
                return -1;
            };
            s
        };
        session.num_samples(sample_str).ok().and_then(|n| i64::try_from(n).ok()).unwrap_or(-1)
    }))
    .unwrap_or(-1)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;

    const TEST_GBZ: &str = "third_party/rust/gbz_base/v0_6/test-data/micb-kir3dl1.gbz";

    // Reference interval covered by the test graph, and the number of
    // haplotype walks it holds there.
    const SAMPLE: &str = "GRCh38";
    const CONTIG: &str = "chr6";
    const START: usize = 31498200;
    const END: usize = 31498400;
    const CONTEXT: usize = 50;
    const EXPECTED_WALKS: usize = 90;
    // micb-kir3dl1.gbz has 90 total haplotypes (44 diploid samples + GRCh38 + CHM13)
    // and 46 total samples in Tags; excluding reference samples yields 88 haplotypes and 44
    // samples.
    const EXPECTED_NON_REF_HAPLOTYPES: usize = 88;
    const EXPECTED_NON_REF_SAMPLES: usize = 44;

    // Walks start at a node boundary, so the padded interval reaches 60 bp
    // before START rather than START - CONTEXT.
    const EXPECTED_START: usize = START - 60;

    #[test] // allow_core_test
    fn query_extracts_haplotype_walks() {
        let db_path =
            PathBuf::from(std::env::var("TEST_TMPDIR").unwrap()).join("micb-kir3dl1.gbz.db");
        GbzBaseSession::construct_from_gbz(Path::new(TEST_GBZ), &db_path).unwrap();
        let mut session = GbzBaseSession::open(&db_path).unwrap();

        assert_eq!(session.num_haplotypes(SAMPLE).unwrap(), EXPECTED_NON_REF_HAPLOTYPES);
        assert_eq!(session.num_samples(SAMPLE).unwrap(), EXPECTED_NON_REF_SAMPLES);
        assert_eq!(session.num_haplotypes("NoSuchSample").unwrap(), EXPECTED_NON_REF_HAPLOTYPES);
        assert_eq!(session.num_samples("NoSuchSample").unwrap(), EXPECTED_NON_REF_SAMPLES);
        assert_eq!(session.num_haplotypes("").unwrap(), EXPECTED_NON_REF_HAPLOTYPES);
        assert_eq!(session.num_samples("").unwrap(), EXPECTED_NON_REF_SAMPLES);

        let reads = session.query(SAMPLE, CONTIG, START, END, CONTEXT).unwrap();
        assert_eq!(reads.len(), EXPECTED_WALKS);
        for read in &reads {
            assert!(read.name.starts_with("haplotype_"), "unexpected name {}", read.name);
            assert_eq!(read.contig, CONTIG);
            assert_eq!(read.start, EXPECTED_START);
            assert!(read.bases.len() > 150, "expected bases > 150 bp, got {}", read.bases.len());
            assert!(!read.cigar.is_empty());
        }

        // A contig the graph does not have is empty, not an error.
        let missing_contig = session.query(SAMPLE, "chrUnknown", START, END, CONTEXT);
        assert!(missing_contig.unwrap().is_empty());

        // A sample the graph does not have is an error.
        let missing_sample = session.query("NoSuchSample", CONTIG, START, END, CONTEXT);
        assert!(matches!(missing_sample, Err(QueryError::NotFound(_))));

        // When a graph has no generic reference paths, query with empty sample is NotFound.
        let missing_generic = session.query("", CONTIG, START, END, CONTEXT);
        assert!(matches!(missing_generic, Err(QueryError::NotFound(_))));
    }

    #[test] // allow_core_test
    fn c_api_query_and_memory_lifecycle() {
        let db_path =
            PathBuf::from(std::env::var("TEST_TMPDIR").unwrap()).join("c_api_test.gbz.db");
        let c_gbz_path = CString::new(TEST_GBZ).unwrap();
        let c_db_path = CString::new(db_path.to_str().unwrap()).unwrap();

        // SAFETY: Pointers passed to C API are valid null-terminated C strings
        // or pointers returned by open/query, used exclusively on this thread,
        // and freed exactly once.
        unsafe {
            assert!(gbz_base_construct(c_gbz_path.as_ptr(), c_db_path.as_ptr()));
            let session = gbz_base_open(c_db_path.as_ptr());
            assert!(!session.is_null());

            let c_sample = CString::new(SAMPLE).unwrap();
            let c_contig = CString::new(CONTIG).unwrap();

            assert_eq!(
                gbz_base_num_haplotypes(session, c_sample.as_ptr()),
                EXPECTED_NON_REF_HAPLOTYPES as i64
            );
            assert_eq!(
                gbz_base_num_samples(session, c_sample.as_ptr()),
                EXPECTED_NON_REF_SAMPLES as i64
            );
            assert_eq!(gbz_base_num_haplotypes(session, std::ptr::null()), 88);
            assert_eq!(gbz_base_num_samples(session, std::ptr::null()), 44);
            let bad_utf8: [u8; 2] = [0xff, 0x00];
            assert_eq!(gbz_base_num_haplotypes(session, bad_utf8.as_ptr().cast::<c_char>()), -1);
            assert_eq!(gbz_base_num_samples(session, bad_utf8.as_ptr().cast::<c_char>()), -1);
            assert_eq!(gbz_base_num_haplotypes(std::ptr::null_mut(), c_sample.as_ptr()), -1);
            assert_eq!(gbz_base_num_samples(std::ptr::null_mut(), c_sample.as_ptr()), -1);

            // 1. Successful packed query with results.
            let res_packed = gbz_base_query_packed(
                session,
                c_sample.as_ptr(),
                c_contig.as_ptr(),
                START,
                END,
                CONTEXT,
            );
            assert!(!res_packed.is_null());
            let rp = &*res_packed;
            assert_eq!(rp.status, STATUS_OK);
            assert!(rp.error.is_null());
            assert_eq!(CStr::from_ptr(rp.contig).to_str().unwrap(), CONTIG);
            assert_eq!(rp.contig_len, CONTIG.len());
            assert_eq!(rp.num_reads, EXPECTED_WALKS);
            assert!(!rp.reads.is_null());
            let packed_slice = std::slice::from_raw_parts(rp.reads, rp.num_reads);
            assert_eq!(packed_slice[0].start, EXPECTED_START);
            assert!(packed_slice[0].bases_len > 150);
            assert!(!packed_slice[0].bases.is_null());
            assert!(packed_slice[0].num_cigar_ops > 0);
            assert!(!packed_slice[0].cigar_ops.is_null());
            gbz_base_free_result_packed(res_packed);

            // 2. Query with empty results (missing contig): reads is NULL when num_reads is 0.
            let c_missing_contig = CString::new("chrUnknown").unwrap();
            let res_packed_empty = gbz_base_query_packed(
                session,
                c_sample.as_ptr(),
                c_missing_contig.as_ptr(),
                START,
                END,
                CONTEXT,
            );
            assert!(!res_packed_empty.is_null());
            let rp_empty = &*res_packed_empty;
            assert_eq!(rp_empty.status, STATUS_OK);
            assert!(rp_empty.error.is_null());
            assert_eq!(rp_empty.num_reads, 0);
            assert!(rp_empty.reads.is_null());
            gbz_base_free_result_packed(res_packed_empty);

            // 3. Query with error (unknown sample).
            let c_missing_sample = CString::new("NoSuchSample").unwrap();
            let res_packed_err = gbz_base_query_packed(
                session,
                c_missing_sample.as_ptr(),
                c_contig.as_ptr(),
                START,
                END,
                CONTEXT,
            );
            assert!(!res_packed_err.is_null());
            let rp_err = &*res_packed_err;
            assert_eq!(rp_err.status, STATUS_NOT_FOUND);
            assert!(!rp_err.error.is_null());
            assert_eq!(rp_err.num_reads, 0);
            assert!(rp_err.reads.is_null());
            gbz_base_free_result_packed(res_packed_err);

            // 4. Null safety for free functions.
            gbz_base_free_result_packed(std::ptr::null_mut());
            gbz_base_close(std::ptr::null_mut());

            // 5. Close session.
            gbz_base_close(session);
        }
    }
}
