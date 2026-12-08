---
name: napkin-similarity
description: MS/MS similarity score that compares two MS/MS spectra. It also reports back the importance of fragments for calculated score. Use it when the user ask for library matching. This is also used in a skill call SubLibMatching. If the user is interested in the annotation of substructures combined with library matching use SubLibMatching instead. 
---

# Napkin Similarity
Compares the similarity between two MS/MS spectra.

## Setup
git clone https://github.com/j-a-dietrich/NapkinSimilarity && cd NapkinSimilarity
pip install -e .

## Usage
from compression_distance import score_spectra

compression_matrix = np.zeros((n, n))
  for i in range(n):
      for j in range(i, n):
          score, _, _, _ = score_spectra(spectra_subset[i], spectra_subset[j], ppm=10)
          compression_matrix[i, j] = score
          compression_matrix[j, i] = score

