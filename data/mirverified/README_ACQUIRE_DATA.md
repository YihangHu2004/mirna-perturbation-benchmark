# Obtain and rebuild miRVerified R3

Download `miRVerified_2026_v3.csv` from its official source under its original terms. Place it at `data/mirverified/external/miRVerified_2026_v3.csv`. Do not commit it. Also place the official/reconstructed Gate-0 registry at `data/mirverified/external/gate0_record_registry.csv`. Run `verify_source.py`, then `build_r3_from_v3.py`. Expected cohort size is 1,895 and expected cohort hash is `e5b65d4ec0014a888ce63ac3f494428e2a8b7c61e81c0da398ebcb7f32885f83`.
