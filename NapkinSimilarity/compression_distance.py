import numpy as np
from numba import njit, prange


@njit
def _calc_score(mz1, int1, mz2, int2, ppm):
    """
    Fast similarity between two already-sorted spectra.

    Returns
    -------
    score : float
        1.0 = identical/best, 0.0 = no matching peaks.
    match_mz : ndarray
        m/z values of matched peaks.
    match_score : ndarray
        Intensity contribution of each matched peak.
    certainty_score : float
        0.0-1.0 estimate of how confidently the spectra match.
    """
    i = 0
    j = 0
    nmax = min(len(mz1), len(mz2))

    match_mz = np.empty(nmax, dtype=np.float64)
    match_score = np.empty(nmax, dtype=np.float64)

    spec1_density = 0.0
    spec2_density = 0.0
    shared_density = 0.0

    for v in int1:
        spec1_density += v

    for v in int2:
        spec2_density += v

    k = 0

    while i < len(mz1) and j < len(mz2):
        mz_a = mz1[i]
        mz_b = mz2[j]

        tol = mz_a * ppm * 1e-6
        diff = mz_a - mz_b

        if abs(diff) <= tol:
            contrib = 0.5 * (int1[i] + int2[j])

            shared_density += contrib

            match_mz[k] = mz_b
            match_score[k] = contrib
            k += 1

            i += 1
            j += 1

        elif diff < 0:
            i += 1
        else:
            j += 1

    # Similarity: 1 = perfect, 0 = completely disjoint
    total_density = spec1_density + spec2_density

    if total_density == 0.0:
        score = 1.0
    else:
        score = 2.0 * shared_density / total_density

    # Match certainty: 1 when all peaks match and peak counts are equal
    if k == 0:
        certainty_score = 0.0
    else:
        certainty_score = k / (k + abs(len(mz1) - len(mz2)))

    return (
        score,
        match_mz[:k],
        match_score[:k],
        certainty_score,
    )


@njit(cache=True)
def _score_only(mz1, int1, s1, e1, mz2, int2, s2, e2, ppm):
    """`_calc_score` without the match arrays, on slices [s:e] of flat arrays.

    Returns (score, n_matched, n1, n2).
    """
    d1 = 0.0
    for t in range(s1, e1):
        d1 += int1[t]
    d2 = 0.0
    for t in range(s2, e2):
        d2 += int2[t]
    shared = 0.0
    k = 0
    i = s1
    j = s2
    while i < e1 and j < e2:
        diff = mz1[i] - mz2[j]
        if abs(diff) <= mz1[i] * ppm * 1e-6:
            shared += 0.5 * (int1[i] + int2[j])
            k += 1
            i += 1
            j += 1
        elif diff < 0:
            i += 1
        else:
            j += 1
    total = d1 + d2
    score = 1.0 if total == 0.0 else 2.0 * shared / total
    return score, k, e1 - s1, e2 - s2


@njit(parallel=True, cache=True)
def _score_against_library(qp_mz, qp_int, ql_mz, ql_int,
                           p_mz, p_int, p_off, l_mz, l_int, l_off, ppm):
    n = len(p_off) - 1
    scores = np.empty(n, dtype=np.float64)
    certainty = np.empty(n, dtype=np.float64)
    n_peak_matches = np.empty(n, dtype=np.int64)
    nqp = len(qp_mz)
    nql = len(ql_mz)
    for r in prange(n):
        ps, pk, pn1, pn2 = _score_only(qp_mz, qp_int, 0, nqp, p_mz, p_int, p_off[r], p_off[r + 1], ppm)
        ls, lk, ln1, ln2 = _score_only(ql_mz, ql_int, 0, nql, l_mz, l_int, l_off[r], l_off[r + 1], ppm)
        scores[r] = 0.5 * (ps + ls)
        pc = 0.0 if pk == 0 else pk / (pk + abs(pn1 - pn2))
        lc = 0.0 if lk == 0 else lk / (lk + abs(ln1 - ln2))
        certainty[r] = 0.5 * (pc + lc)
        n_peak_matches[r] = pk
    return scores, certainty, n_peak_matches


def prepare_library(prepared_spectra):
    """Pack the output of `prepare_spectrum` for many spectra into flat arrays for `score_against_library`."""
    def pack(a, b):
        mz = [p[a] for p in prepared_spectra]
        it = [p[b] for p in prepared_spectra]
        off = np.zeros(len(mz) + 1, dtype=np.int64)
        off[1:] = np.cumsum([len(x) for x in mz])
        cat = lambda xs: np.concatenate(xs) if xs else np.empty(0, dtype=np.float64)
        return cat(mz), cat(it), off
    return pack(0, 1) + pack(2, 3)


def score_against_library(prepared_query, prepared_library, ppm=10):
    """
    Score one prepared query against every spectrum of a `prepare_library` result
    in one compiled (parallel) call.

    Returns arrays (score, certainty_score, n_peak_matches), one value per library
    spectrum, identical to what `score_prepared` gives pair by pair.
    """
    qp_mz, qp_int, ql_mz, ql_int = prepared_query
    return _score_against_library(qp_mz, qp_int, ql_mz, ql_int, *prepared_library, float(ppm))


def _sorted_arrays(fragments):
    """Sorted (mz, intensities) float64 arrays of a matchms Fragments object (empty if None)."""
    if fragments is None:
        empty = np.empty(0, dtype=np.float64)
        return empty, empty
    mz = np.asarray(fragments.mz, dtype=np.float64)
    intensities = np.asarray(fragments.intensities, dtype=np.float64)
    order = np.argsort(mz)
    return mz[order], intensities[order]


def prepare_spectrum(spec):
    """
    Extract the sorted peak and loss arrays of a matchms spectrum once.

    Use together with `score_prepared` when the same spectra are compared many
    times (e.g. library matching): matchms copies the peaks and recomputes the
    losses every time they are accessed, which dominates the runtime otherwise.
    """
    peak_mz, peak_int = _sorted_arrays(spec.peaks)
    loss_mz, loss_int = _sorted_arrays(spec.losses)
    return peak_mz, peak_int, loss_mz, loss_int


def score_spectra(spec1, spec2, ppm=10):
    """
    Compare two spectra using peaks + losses.

    Returns
    -------
    score : float
        1 = best match, 0 = worst match.
    match_mz : ndarray
        m/z values of the matched peaks (taken from spec2).
    match_score : ndarray
        Scores/intensity contributions of the matched peaks.
    certainty_score : float
        1 = very certain match, 0 = no matching evidence.
    """
    return score_prepared(prepare_spectrum(spec1), prepare_spectrum(spec2), ppm)


def score_prepared(prepared1, prepared2, ppm=10):
    """Same as `score_spectra`, but for the output of `prepare_spectrum`."""
    p1_mz, p1_int, l1_mz, l1_int = prepared1
    p2_mz, p2_int, l2_mz, l2_int = prepared2

    peak_score, peak_mz, peak_match_score, peak_certainty = _calc_score(
        p1_mz, p1_int, p2_mz, p2_int, ppm
    )

    loss_score, loss_mz, loss_match_score, loss_certainty = _calc_score(
        l1_mz, l1_int, l2_mz, l2_int, ppm
    )

    score = 0.5 * (peak_score + loss_score)

    #match_mz = np.concatenate((peak_mz, loss_mz)) # nice but requires losses in SubLib
    #match_score = np.concatenate((peak_match_score, loss_match_score)) # nice but requires losses in SubLib

    certainty_score = 0.5 * (peak_certainty + loss_certainty)

    return score, peak_mz, peak_match_score, certainty_score