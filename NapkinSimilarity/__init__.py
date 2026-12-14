"""NapkinSimilarity: an MS/MS similarity score that can be explained on a napkin."""
from .compression_distance import (prepare_library, prepare_spectrum, score_against_library, score_prepared,
                                   score_spectra)

__all__ = ["score_spectra", "prepare_spectrum", "score_prepared", "prepare_library", "score_against_library"]
