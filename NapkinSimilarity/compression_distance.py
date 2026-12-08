import numpy as np
from numba import njit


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


def score_spectra(spec1, spec2, ppm=10):
    """
    Compare two spectra using peaks + losses.

    Returns
    -------
    score : float
        1 = best match, 0 = worst match.
    match_mz : ndarray
        m/z values of all matched peaks/losses.
    match_score : ndarray
        Scores/intensity contributions of all matches.
    certainty_score : float
        1 = very certain match, 0 = no matching evidence.
    """
    # Sort once
    p1 = np.argsort(spec1.peaks.mz)
    p2 = np.argsort(spec2.peaks.mz)

    l1 = np.argsort(spec1.losses.mz)
    l2 = np.argsort(spec2.losses.mz)

    peak_score, peak_mz, peak_match_score, peak_certainty = _calc_score(
        spec1.peaks.mz[p1],
        spec1.peaks.intensities[p1],
        spec2.peaks.mz[p2],
        spec2.peaks.intensities[p2],
        ppm,
    )

    loss_score, loss_mz, loss_match_score, loss_certainty = _calc_score(
        spec1.losses.mz[l1],
        spec1.losses.intensities[l1],
        spec2.losses.mz[l2],
        spec2.losses.intensities[l2],
        ppm,
    )

    score = 0.5 * (peak_score + loss_score)

    #match_mz = np.concatenate((peak_mz, loss_mz)) # nice but requires losses in SubLib
    #match_score = np.concatenate((peak_match_score, loss_match_score)) # nice but requires losses in SubLib

    certainty_score = 0.5 * (peak_certainty + loss_certainty)

    return score, peak_mz, peak_match_score, certainty_score