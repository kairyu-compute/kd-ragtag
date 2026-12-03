//! Native Rust data plane for kd-ragtag (SetterScaf).
//!
//! Accelerates PAF parsing, Assemblytics planesweep unique-anchor filtering,
//! query-containment filtering, interval union length, and alignment merging
//! with exact parity to upstream RagTag v2.1.1.

use memchr::memchr_iter;
use rustc_hash::{FxHashMap, FxHashSet};
use std::fs::File;
use std::io::{BufRead, BufReader};

#[cfg(feature = "extension-module")]
use pyo3::exceptions::PyValueError;
#[cfg(feature = "extension-module")]
use pyo3::prelude::*;
#[cfg(feature = "extension-module")]
use pyo3::types::PyDict;

/// Exact iterative equivalent of RagTag's recursive binary_search(query, numbers, 0, len).
#[inline]
fn ragtag_binary_search(query: i64, numbers: &[i64]) -> usize {
    let mut left: usize = 0;
    let mut right: usize = numbers.len();
    while left < right {
        let mid = (right + left) / 2;
        if query == numbers[mid] {
            return mid;
        } else if query < numbers[mid] {
            right = mid;
        } else {
            left = mid + 1;
        }
    }
    right
}

/// Exact planesweep unique-anchor filter matching ragtag_utilities.utilities.summarize_planesweep.
pub fn summarize_planesweep_impl(
    starts: &[i64],
    ends: &[i64],
    unique_length_required: i64,
    keep_small_uniques: bool,
) -> Vec<usize> {
    let n = starts.len();
    if n == 0 {
        return Vec::new();
    }
    if n == 1 {
        if keep_small_uniques || (ends[0] - starts[0]).abs() >= unique_length_required {
            return vec![0];
        } else {
            return Vec::new();
        }
    }

    // Event flag: true = "start", false = "stop".
    // Rust slice::sort_by_key is guaranteed stable, matching Python's sorted(..., key=itemgetter(0)).
    let mut events: Vec<(i64, bool)> = Vec::with_capacity(n * 2);
    for i in 0..n {
        events.push((starts[i], true));
        events.push((ends[i], false));
    }
    events.sort_by_key(|&(pos, _)| pos);

    let mut current_coverage: i64 = 0;
    let mut last_position: i64 = -1;
    let mut lefts: Vec<i64> = Vec::with_capacity(n);
    let mut rights: Vec<i64> = Vec::with_capacity(n);

    for &(pos, is_start) in &events {
        if current_coverage == 1 {
            lefts.push(last_position);
            rights.push(pos);
        }
        if is_start {
            current_coverage += 1;
        } else {
            current_coverage -= 1;
        }
        last_position = pos;
    }

    let m = lefts.len();
    let mut keep = Vec::new();
    for linecounter in 0..n {
        let qmin = starts[linecounter];
        let qmax = ends[linecounter];
        let mut i = ragtag_binary_search(qmin, &lefts);
        let mut exact_match = false;
        if i < m && lefts[i] == qmin && rights[i] == qmax {
            exact_match = true;
        }
        let mut sum_uniq: i64 = 0;
        while i < m && lefts[i] >= qmin && rights[i] <= qmax {
            sum_uniq += rights[i] - lefts[i];
            i += 1;
        }
        if sum_uniq >= unique_length_required || (keep_small_uniques && exact_match) {
            keep.push(linecounter);
        }
    }
    keep
}

/// Exact O(N log N) equivalent of ContigAlignment.filter_query_contained() (O(N^2) in stock RagTag).
///
/// Drops index j if there exists any index i != j with qs[i] <= qs[j] and qe[i] >= qe[j],
/// breaking identical (qs, qe) ties by retaining only the earliest original index.
pub fn filter_query_contained_impl(q_starts: &[i64], q_ends: &[i64]) -> Vec<usize> {
    let n = q_starts.len();
    if n <= 1 {
        return (0..n).collect();
    }
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_unstable_by(|&a, &b| {
        q_starts[a]
            .cmp(&q_starts[b])
            .then_with(|| q_ends[b].cmp(&q_ends[a]))
            .then_with(|| a.cmp(&b))
    });

    let mut kept = Vec::with_capacity(n);
    let mut max_end = i64::MIN;
    for idx in order {
        if q_ends[idx] > max_end {
            max_end = q_ends[idx];
            kept.push(idx);
        }
    }
    kept.sort_unstable();
    kept
}

/// Exact O(N log N) interval union length matching ContigAlignment._get_best_ref_header / _get_location_confidence.
pub fn union_interval_length_impl(starts: &[i64], ends: &[i64]) -> i64 {
    let n = starts.len();
    if n == 0 {
        return 0;
    }
    let mut pairs: Vec<(i64, i64)> = starts.iter().copied().zip(ends.iter().copied()).collect();
    pairs.sort_unstable_by_key(|&(s, _)| s);
    let mut total: i64 = 0;
    let mut max_end: i64 = -1;
    for (s, e) in pairs {
        let start_new = if s > max_end { s } else { max_end };
        if e > start_new {
            total += e - start_new;
        }
        if e > max_end {
            max_end = e;
        }
    }
    total
}

#[inline]
fn average_mapqs_py(q1: i64, q2: i64) -> i64 {
    let p1 = 10.0_f64.powf((q1 as f64) / -10.0);
    let p2 = 10.0_f64.powf((q2 as f64) / -10.0);
    let avg_p = (p1 + p2) / 2.0;
    (-10.0 * avg_p.log10()).round_ties_even() as i64
}

pub struct MergedAlns {
    pub query_starts: Vec<i64>,
    pub query_ends: Vec<i64>,
    pub strands: Vec<String>,
    pub ref_headers: Vec<String>,
    pub ref_lens: Vec<i64>,
    pub ref_starts: Vec<i64>,
    pub ref_ends: Vec<i64>,
    pub residue_matches: Vec<i64>,
    pub aln_lens: Vec<i64>,
    pub mapqs: Vec<i64>,
}

/// Exact O(N log N) sort_by_ref + O(N) merge + O(N log N) filter_query_contained
/// matching ContigAlignment.merge_alns() without O(N^2) Python list.pop() shifting.
#[allow(clippy::too_many_arguments)]
pub fn merge_alns_impl(
    q_starts: &[i64],
    q_ends: &[i64],
    strands: &[String],
    ref_headers: &[String],
    ref_lens: &[i64],
    ref_starts: &[i64],
    ref_ends: &[i64],
    residue_matches: &[i64],
    aln_lens: &[i64],
    mapqs: &[i64],
    merge_dist: i64,
    careful_merge: bool,
) -> MergedAlns {
    let n = ref_headers.len();
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_unstable_by(|&a, &b| {
        ref_headers[a]
            .cmp(&ref_headers[b])
            .then_with(|| ref_starts[a].cmp(&ref_starts[b]))
            .then_with(|| ref_ends[a].cmp(&ref_ends[b]))
            .then_with(|| a.cmp(&b))
    });

    let mut m_qs: Vec<i64> = Vec::with_capacity(n);
    let mut m_qe: Vec<i64> = Vec::with_capacity(n);
    let mut m_st: Vec<String> = Vec::with_capacity(n);
    let mut m_rh: Vec<String> = Vec::with_capacity(n);
    let mut m_rl: Vec<i64> = Vec::with_capacity(n);
    let mut m_rs: Vec<i64> = Vec::with_capacity(n);
    let mut m_re: Vec<i64> = Vec::with_capacity(n);
    let mut m_rm: Vec<i64> = Vec::with_capacity(n);
    let mut m_al: Vec<i64> = Vec::with_capacity(n);
    let mut m_mq: Vec<i64> = Vec::with_capacity(n);

    for idx in order {
        if let Some(last) = m_rh.len().checked_sub(1) {
            let r_dist = ref_starts[idx] - m_re[last];
            let q_dist = if m_st[last] == "+" {
                q_starts[idx] - m_qe[last]
            } else {
                m_qs[last] - q_ends[idx]
            };
            let same_ref = m_rh[last] == ref_headers[idx];
            let same_strand = m_st[last] == strands[idx];
            let r_ok = (-merge_dist) <= r_dist && r_dist <= merge_dist;
            let q_ok = !careful_merge || ((-merge_dist) <= q_dist && q_dist <= merge_dist);

            if same_ref && same_strand && r_ok && q_ok {
                if q_starts[idx] < m_qs[last] {
                    m_qs[last] = q_starts[idx];
                }
                if q_ends[idx] > m_qe[last] {
                    m_qe[last] = q_ends[idx];
                }
                if ref_starts[idx] < m_rs[last] {
                    m_rs[last] = ref_starts[idx];
                }
                if ref_ends[idx] > m_re[last] {
                    m_re[last] = ref_ends[idx];
                }
                let perc_i = (m_rm[last] as f64) / (m_al[last] as f64);
                let perc_j = (residue_matches[idx] as f64) / (aln_lens[idx] as f64);
                let avg_perc = (perc_i + perc_j) / 2.0;
                let new_aln_len = m_re[last] - m_rs[last];
                m_al[last] = new_aln_len;
                m_rm[last] = (avg_perc * (new_aln_len as f64)).round_ties_even() as i64;
                m_mq[last] = average_mapqs_py(m_mq[last], mapqs[idx]);
                continue;
            }
        }
        m_qs.push(q_starts[idx]);
        m_qe.push(q_ends[idx]);
        m_st.push(strands[idx].clone());
        m_rh.push(ref_headers[idx].clone());
        m_rl.push(ref_lens[idx]);
        m_rs.push(ref_starts[idx]);
        m_re.push(ref_ends[idx]);
        m_rm.push(residue_matches[idx]);
        m_al.push(aln_lens[idx]);
        m_mq.push(mapqs[idx]);
    }

    let kept = filter_query_contained_impl(&m_qs, &m_qe);
    MergedAlns {
        query_starts: kept.iter().map(|&i| m_qs[i]).collect(),
        query_ends: kept.iter().map(|&i| m_qe[i]).collect(),
        strands: kept.iter().map(|&i| m_st[i].clone()).collect(),
        ref_headers: kept.iter().map(|&i| m_rh[i].clone()).collect(),
        ref_lens: kept.iter().map(|&i| m_rl[i]).collect(),
        ref_starts: kept.iter().map(|&i| m_rs[i]).collect(),
        ref_ends: kept.iter().map(|&i| m_re[i]).collect(),
        residue_matches: kept.iter().map(|&i| m_rm[i]).collect(),
        aln_lens: kept.iter().map(|&i| m_al[i]).collect(),
        mapqs: kept.iter().map(|&i| m_mq[i]).collect(),
    }
}

pub struct ContigGroup {
    pub query_header: String,
    pub query_len: i64,
    pub query_starts: Vec<i64>,
    pub query_ends: Vec<i64>,
    pub strands: Vec<String>,
    pub ref_headers: Vec<String>,
    pub ref_lens: Vec<i64>,
    pub ref_starts: Vec<i64>,
    pub ref_ends: Vec<i64>,
    pub residue_matches: Vec<i64>,
    pub aln_lens: Vec<i64>,
    pub mapqs: Vec<i64>,
}

#[inline]
fn parse_i64_bytes(b: &[u8]) -> Result<i64, String> {
    let s = std::str::from_utf8(b).map_err(|e| format!("Invalid UTF-8 in PAF: {}", e))?;
    s.parse::<i64>()
        .map_err(|e| format!("Invalid integer '{}' in PAF: {}", s, e))
}

/// Stream-parse a PAF file and group alignments by query contig in exact first-seen order.
pub fn parse_paf_grouped_impl(
    path: &str,
    query_blacklist: &FxHashSet<String>,
    ref_blacklist: &FxHashSet<String>,
) -> Result<Vec<ContigGroup>, String> {
    let file = File::open(path).map_err(|e| format!("Unable to open PAF '{}': {}", path, e))?;
    let mut reader = BufReader::with_capacity(262_144, file);
    let mut groups: Vec<ContigGroup> = Vec::new();
    let mut index_map: FxHashMap<String, usize> = FxHashMap::default();
    let mut line_buf: Vec<u8> = Vec::with_capacity(4096);

    loop {
        line_buf.clear();
        let n = reader
            .read_until(b'\n', &mut line_buf)
            .map_err(|e| format!("Error reading PAF '{}': {}", path, e))?;
        if n == 0 {
            break;
        }
        // Trim trailing whitespace matching Python line.rstrip()
        while let Some(&b) = line_buf.last() {
            if b == b'\n' || b == b'\r' || b == b' ' || b == b'\t' {
                line_buf.pop();
            } else {
                break;
            }
        }
        if line_buf.is_empty() {
            continue;
        }

        // Locate the first 12 tab-delimited columns using SIMD memchr
        let mut col_starts = [0usize; 12];
        let mut col_ends = [0usize; 12];
        let mut col_idx = 0usize;
        let mut prev = 0usize;
        for tab_pos in memchr_iter(b'\t', &line_buf) {
            col_starts[col_idx] = prev;
            col_ends[col_idx] = tab_pos;
            col_idx += 1;
            prev = tab_pos + 1;
            if col_idx == 12 {
                break;
            }
        }
        if col_idx < 12 {
            col_starts[col_idx] = prev;
            col_ends[col_idx] = line_buf.len();
            col_idx += 1;
        }
        if col_idx < 12 {
            return Err("PAF line has fewer than 12 columns".to_string());
        }

        let q_header = std::str::from_utf8(&line_buf[col_starts[0]..col_ends[0]])
            .map_err(|e| format!("Invalid UTF-8 query header: {}", e))?;
        let r_header = std::str::from_utf8(&line_buf[col_starts[5]..col_ends[5]])
            .map_err(|e| format!("Invalid UTF-8 ref header: {}", e))?;

        let q_len = parse_i64_bytes(&line_buf[col_starts[1]..col_ends[1]])?;
        let q_start = parse_i64_bytes(&line_buf[col_starts[2]..col_ends[2]])?;
        let q_end = parse_i64_bytes(&line_buf[col_starts[3]..col_ends[3]])?;
        let strand = std::str::from_utf8(&line_buf[col_starts[4]..col_ends[4]])
            .map_err(|e| format!("Invalid UTF-8 strand: {}", e))?;
        let r_len = parse_i64_bytes(&line_buf[col_starts[6]..col_ends[6]])?;
        let r_start = parse_i64_bytes(&line_buf[col_starts[7]..col_ends[7]])?;
        let r_end = parse_i64_bytes(&line_buf[col_starts[8]..col_ends[8]])?;
        let num_match = parse_i64_bytes(&line_buf[col_starts[9]..col_ends[9]])?;
        let aln_len = parse_i64_bytes(&line_buf[col_starts[10]..col_ends[10]])?;
        let mapq = parse_i64_bytes(&line_buf[col_starts[11]..col_ends[11]])?;

        if q_start > q_end || r_start > r_end {
            return Err("Start coordinates should always be <= end coordinates".to_string());
        }

        if query_blacklist.contains(q_header) || ref_blacklist.contains(r_header) {
            continue;
        }

        if let Some(&gidx) = index_map.get(q_header) {
            let g = &mut groups[gidx];
            g.query_starts.push(q_start);
            g.query_ends.push(q_end);
            g.strands.push(strand.to_string());
            g.ref_headers.push(r_header.to_string());
            g.ref_lens.push(r_len);
            g.ref_starts.push(r_start);
            g.ref_ends.push(r_end);
            g.residue_matches.push(num_match);
            g.aln_lens.push(aln_len);
            g.mapqs.push(mapq);
        } else {
            let gidx = groups.len();
            let qh = q_header.to_string();
            index_map.insert(qh.clone(), gidx);
            groups.push(ContigGroup {
                query_header: qh,
                query_len: q_len,
                query_starts: vec![q_start],
                query_ends: vec![q_end],
                strands: vec![strand.to_string()],
                ref_headers: vec![r_header.to_string()],
                ref_lens: vec![r_len],
                ref_starts: vec![r_start],
                ref_ends: vec![r_end],
                residue_matches: vec![num_match],
                aln_lens: vec![aln_len],
                mapqs: vec![mapq],
            });
        }
    }

    Ok(groups)
}

#[cfg(feature = "extension-module")]
#[pyfunction]
fn summarize_planesweep(
    starts: Vec<i64>,
    ends: Vec<i64>,
    unique_length_required: i64,
    keep_small_uniques: bool,
) -> PyResult<Vec<usize>> {
    if starts.len() != ends.len() {
        return Err(PyValueError::new_err("starts and ends length mismatch"));
    }
    Ok(summarize_planesweep_impl(
        &starts,
        &ends,
        unique_length_required,
        keep_small_uniques,
    ))
}

#[cfg(feature = "extension-module")]
#[pyfunction]
fn filter_query_contained(q_starts: Vec<i64>, q_ends: Vec<i64>) -> PyResult<Vec<usize>> {
    if q_starts.len() != q_ends.len() {
        return Err(PyValueError::new_err("q_starts and q_ends length mismatch"));
    }
    Ok(filter_query_contained_impl(&q_starts, &q_ends))
}

#[cfg(feature = "extension-module")]
#[pyfunction]
fn union_interval_length(starts: Vec<i64>, ends: Vec<i64>) -> PyResult<i64> {
    if starts.len() != ends.len() {
        return Err(PyValueError::new_err("starts and ends length mismatch"));
    }
    Ok(union_interval_length_impl(&starts, &ends))
}

#[cfg(feature = "extension-module")]
#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn merge_alns_fast(
    q_starts: Vec<i64>,
    q_ends: Vec<i64>,
    strands: Vec<String>,
    ref_headers: Vec<String>,
    ref_lens: Vec<i64>,
    ref_starts: Vec<i64>,
    ref_ends: Vec<i64>,
    residue_matches: Vec<i64>,
    aln_lens: Vec<i64>,
    mapqs: Vec<i64>,
    merge_dist: i64,
    careful_merge: bool,
) -> PyResult<(
    Vec<i64>,
    Vec<i64>,
    Vec<String>,
    Vec<String>,
    Vec<i64>,
    Vec<i64>,
    Vec<i64>,
    Vec<i64>,
    Vec<i64>,
    Vec<i64>,
)> {
    let m = merge_alns_impl(
        &q_starts,
        &q_ends,
        &strands,
        &ref_headers,
        &ref_lens,
        &ref_starts,
        &ref_ends,
        &residue_matches,
        &aln_lens,
        &mapqs,
        merge_dist,
        careful_merge,
    );
    Ok((
        m.query_starts,
        m.query_ends,
        m.strands,
        m.ref_headers,
        m.ref_lens,
        m.ref_starts,
        m.ref_ends,
        m.residue_matches,
        m.aln_lens,
        m.mapqs,
    ))
}

#[cfg(feature = "extension-module")]
#[pyfunction]
fn parse_paf_grouped<'py>(
    py: Python<'py>,
    path: &str,
    query_blacklist: Vec<String>,
    ref_blacklist: Vec<String>,
) -> PyResult<Bound<'py, PyDict>> {
    let qbl: FxHashSet<String> = query_blacklist.into_iter().collect();
    let rbl: FxHashSet<String> = ref_blacklist.into_iter().collect();
    let groups = parse_paf_grouped_impl(path, &qbl, &rbl).map_err(PyValueError::new_err)?;
    let out = PyDict::new(py);
    for g in groups {
        let tup = (
            g.query_len,
            g.query_starts,
            g.query_ends,
            g.strands,
            g.ref_headers,
            g.ref_lens,
            g.ref_starts,
            g.ref_ends,
            g.residue_matches,
            g.aln_lens,
            g.mapqs,
        );
        out.set_item(g.query_header, tup)?;
    }
    Ok(out)
}

#[cfg(feature = "extension-module")]
#[pyfunction]
fn core_info<'py>(py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    d.set_item("name", "kd-ragtag-core")?;
    d.set_item("version", "0.1.0rc2")?;
    d.set_item("abi3", true)?;
    d.set_item("libhts_linked", false)?;
    Ok(d)
}

#[cfg(feature = "extension-module")]
#[pymodule]
fn _rust_core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(summarize_planesweep, m)?)?;
    m.add_function(wrap_pyfunction!(filter_query_contained, m)?)?;
    m.add_function(wrap_pyfunction!(union_interval_length, m)?)?;
    m.add_function(wrap_pyfunction!(merge_alns_fast, m)?)?;
    m.add_function(wrap_pyfunction!(parse_paf_grouped, m)?)?;
    m.add_function(wrap_pyfunction!(core_info, m)?)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn stock_filter_query_contained_ref(qs: &[i64], qe: &[i64]) -> Vec<usize> {
        let n = qs.len();
        let mut cidx = vec![false; n];
        for i in 0..n {
            for j in 0..n {
                if i == j {
                    continue;
                }
                if qs[i] <= qs[j] && qe[i] >= qe[j] && !cidx[i] {
                    cidx[j] = true;
                }
            }
        }
        (0..n).filter(|&i| !cidx[i]).collect()
    }

    #[test]
    fn test_filter_query_contained_matches_quadratic_reference() {
        // Deterministic LCG covering identical intervals, strict containment, ties, and overlaps
        let mut seed: u64 = 20261130;
        let mut next_u64 = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            seed
        };
        for _ in 0..200 {
            let n = (next_u64() % 40) as usize;
            let mut qs = Vec::with_capacity(n);
            let mut qe = Vec::with_capacity(n);
            for _ in 0..n {
                let a = (next_u64() % 20) as i64;
                let b = a + (next_u64() % 15) as i64;
                qs.push(a);
                qe.push(b);
            }
            let expected = stock_filter_query_contained_ref(&qs, &qe);
            let got = filter_query_contained_impl(&qs, &qe);
            assert_eq!(got, expected, "Mismatch for qs={:?} qe={:?}", qs, qe);
        }
    }

    #[test]
    fn test_summarize_planesweep_basic() {
        let starts = vec![0, 500, 1000, 3000];
        let ends = vec![1200, 1200, 2500, 3500];
        let kept = summarize_planesweep_impl(&starts, &ends, 400, true);
        assert_eq!(kept, vec![0, 2, 3]);
        let kept_no_small = summarize_planesweep_impl(&starts, &ends, 600, false);
        assert_eq!(kept_no_small, vec![2]);
    }

    #[test]
    fn test_union_interval_length() {
        let starts = vec![10, 0, 5, 30];
        let ends = vec![20, 8, 12, 40];
        assert_eq!(union_interval_length_impl(&starts, &ends), 30);
    }

    #[test]
    fn test_merge_alns_reverse_strand() {
        let m = merge_alns_impl(
            &[420000, 210000, 0],
            &[620000, 410000, 200000],
            &["-".into(), "-".into(), "-".into()],
            &["r".into(), "r".into(), "r".into()],
            &[10000000, 10000000, 10000000],
            &[1000000, 1210000, 1420000],
            &[1200000, 1410000, 1620000],
            &[200000, 200000, 200000],
            &[200000, 200000, 200000],
            &[60, 60, 60],
            100000,
            true,
        );
        assert_eq!(m.query_starts, vec![0]);
        assert_eq!(m.query_ends, vec![620000]);
        assert_eq!(m.ref_starts, vec![1000000]);
        assert_eq!(m.ref_ends, vec![1620000]);
    }
}
