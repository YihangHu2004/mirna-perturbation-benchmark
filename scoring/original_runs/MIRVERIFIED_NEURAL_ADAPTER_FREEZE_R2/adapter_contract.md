# R2 adapter contract

Manakov uses the recovered miRBench encoder: sequence normalization T→U, fixed (50,20) binding matrix, zero-filled remainder, no model-driven window movement. R3 observed target max is below 50 and miRNA max is below 20, so truncation is not triggered. Mimosa uses the recovered official preprocessing: T→U, right-X pad target to 40 and miRNA to 30; no truncation is applied by the official runner for these R3 sequences. Both contracts are deterministic and outcome-blind.
