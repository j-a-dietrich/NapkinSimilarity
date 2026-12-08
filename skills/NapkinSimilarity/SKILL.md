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

from matchms.importing import load_from_mgf
import NapkinSimilarity

needs to be updated