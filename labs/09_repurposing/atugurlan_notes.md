## Exercise 1

Disease D03, 500 replicates, seed 42. A target in the module contributes distance zero. A candidate with any unreachable target is unscorable, because dropping that target would change the average being compared.

| Drug | Targets | Distance | Null mean | z-score | Raw rank | Adjusted rank |
|---|---:|---:|---:|---:|---:|---:|
| R016 | 1 | 1.000 | 5.724 | -3.409 | 2 | 3 |
| R033 | 2 | 1.500 | 5.413 | -3.988 | 3 | 2 |

R033 moves ahead of R016 after degree matching because its distance is more unusual relative to its baseline. Its targets follow `P03_05 -> P03_04` and `P03_08 -> P03_07 -> P03_06`, giving distances 1 and 2 and a mean of 1.5. Missing interactions or incorrect module annotations could change the ranking.

## Exercise 2

All three methods rank the same 72 candidates per held-out disease. The table shows known associations recovered in the top five, out of three known associations per disease.

| Disease | Distance | Logistic | Without pathway |
|---|---:|---:|---:|
| D03 | 1/3 | 3/3 | 2/3 |
| D06 | 1/3 | 2/3 | 1/3 |
| D09 | 2/3 | 3/3 | 2/3 |
| D12 | 1/3 | 2/3 | 1/3 |
| Macro recall@5 | 0.4167 | 0.8333 | 0.5000 |

For D06, R031 moves from rank 6 by distance to rank 2 with logistic regression, then returns to rank 6 without pathway overlap. It has distance 3.5, two targets, and pathway overlap 1.0. Removing the pathway feature reduces D06 recall@5 from 0.6667 to 0.3333.

Recall@5 measures recovery of known catalog entries. Unlabeled pairs may still be useful, and these results come from simulated data. A real candidate would need independent target evidence and testing in disease-relevant cells, including a toxicity control.

MLflow experiment `BDHB Drug Repurposing`, parent run `exercise02`, ID `a1bddae879974b60ba1db8ba3c9193b7`. The child-run macro and D06 metrics match the values above.
