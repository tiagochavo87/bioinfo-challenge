# Validation against PAML

Data: the 5 α/β-globin sequences (855 nt) shipped with PAML (`examples/abglobin.nuc`), and the dN/dS values PAML itself prints for them (`examples/YN00abglobin.result.txt`). PAML values have 4 decimals, so a difference ≤ 0.0001 means identical output. Bio.codonalign (Biopython) is shown for comparison.

| Quantity | EvoRate vs PAML, max abs. difference | Bio.codonalign vs PAML, max abs. difference | Bio.codonalign vs PAML, max relative difference |
|---|---:|---:|---:|
| NG86 dN | 0.00004 | 0.0017 | 0.9% |
| NG86 dS | 0.00005 | 0.0596 | 5.9% |
| ML dN | 0.00004 | 0.0014 | 1.6% |
| ML dS | 0.00008 | 0.4150 | 14.7% |

ML κ: max abs. difference 0.0000. Log-likelihood: EvoRate is lower by up to 0.095 units (PAML prints one decimal) although t, κ, ω, dN and dS agree to the 4 decimals PAML prints; the offset does not move the estimates and its cause (likely a detail of how PAML stores codon frequencies) has not been tracked down.

LWL85 has no PAML reference in this file. EvoRate follows the definition of Li, Wu & Luo (1985) as coded in PAML's yn00 (degeneracy averaged over both codons). Bio.codonalign's LWL85 differs (max |ΔdS| = 0.0503): its dS formula multiplies A2 by L4 instead of L2, and it takes degeneracy classes from the first codon only.

Per-pair numbers: `validation.tsv`.
