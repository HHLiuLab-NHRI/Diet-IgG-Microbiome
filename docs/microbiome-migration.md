# Figure 1 and 3 source-data migration

Source: historical snapshot 1b6878a69e5bfd3a88996aff809330939a68889a. Selected manuscript-relevant files extracted from 05B (blob 67f85ca49978eb3b11ff1a1bdbac5f8d9ef1ba66), 05F (blob aa5115e27c3407ffda73f39cf3825491512a4ab3) and 06G (blob 0ab778d6ab7aba35dd3a4ffb03eb143540e172d1) accepted archives. Compressed payload CRCs checked. Data files use original feature/sample IDs, not unrelated study material. Some reference tables were subset to final-panel rows. The three 05F input tables and saved wild-bootstrap signs are the original model-level inputs. Figure 1B is replayable from mouse-level distances, not from raw community profiles. Figure 1C was subsequently recovered from the author-supplied original 04E matrix, metadata and checksum-matched 05C review archive. Its 9,999-draw bootstrap was independently replayed and validated; see `docs/figure1c-required-inputs.md`.

Figure 3 source matrices are sequence-SHA-256-aligned. The shared feature union has 379 rows, of which 270 occur in bead libraries. This independently confirms the previous provisional K=379; it is unrelated to the 379 pathways in Fig. 1. An independent numerical check of the complete count matrices reproduced the 540-test mean-difference permutation BH family, 290-test delayed sign-test BH family and 12-test richness permutation BH family. The candidate pairwise rank tests in the manuscript are distinct from the mean-difference screening family. The historical screening and richness permutation calculations must not be mislabeled Mann–Whitney tests; the candidate pairwise rank tests are replayed in the existing table script. Raw FASTQ-to-ASV reconstruction is not yet reproduced.

Migration-stage numerical checks:

```json
{
  "matrix_shapes": {
    "bead": [
      379,
      11
    ],
    "early": [
      317,
      33
    ],
    "delayed": [
      290,
      48
    ]
  },
  "bead_positive_features": 270,
  "shared_features": 379,
  "depth": 13084,
  "candidate_group_means": [
    -1.5097036064378524,
    -3.2344673553571757,
    -3.928998563361972
  ],
  "full_bead_test_count": 540,
  "min_bead_q": 0.26150121065375304,
  "delayed_candidate_p": 0.00634765625,
  "delayed_candidate_q": 0.03916638962765957,
  "richness_ratio_p": [
    0.02857142857142857,
    0.02857142857142857,
    0.00909090909090909
  ],
  "richness_ratio_q": [
    0.0380952380952381,
    0.0380952380952381,
    0.0380952380952381
  ]
}
```

The original source archive remains unchanged. The standalone replay subsequently passed both full-checkout workstation and hosted CI validation.
