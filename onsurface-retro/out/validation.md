# Validation

## Inverse: target -> literature precursor rank

| case | routes | literature monomer | rank (tie range) | fwd sel | notes |
|---|---|---|---|---|---|
| 7agnr-dbba | 37 | `Brc1c2ccccc2c(-c2c3ccccc3c(Br)c3ccccc23)c2ccccc12` | 1 | 1.00 |  |
| 9agnr-dbtp | 2256 | `Brc1ccc(Br)c(-c2ccccc2)c1-c1ccccc1` | 1 (1-2) | 1.00 |  |
| 5agnr-dbp | 52 | `Brc1ccc2c3cccc4c(Br)ccc(c5cccc1c52)c43` | 1 (1-2) | 0.85 | 3,9 and 3,10 isomers both reported |
| 5agnr-dbp | 52 | `Brc1ccc2c3ccc(Br)c4cccc(c5cccc1c52)c43` | 1 (1-2) | 0.85 | 3,9 and 3,10 isomers both reported |
| ppp-dbtp-3agnr | 3 | `Brc1ccc(-c2ccc(-c3ccc(Br)cc3)cc2)cc1` | 1 (1-2) | 1.00 | PPP is the Ullmann product; lateral fusion to wider ribbons is not modelled |
| 6zgnr-monomer1a | 1964 | `Cc1cc(C)cc(-c2ccc(-c3c4c(ccc5ccc(Br)cc54)cc4ccc5ccc(Br)cc5c34)cc2)c1` | 1 | 1.00 | methyl ring closure inside a polymer |
| chevron-tptp | 10755 | `Brc1ccc2c3ccc(Br)cc3c3c(-c4ccccc4)c(-c4ccccc4)c(-c4ccccc4)c(-c4ccccc4)c3c2c1` | 1 | 1.00 | target = forward product of the published monomer (not independent) |
| rhombene4-ovalene | 3834 | `Cc1cccc(C)c1-c1c2ccc3ccc4ccc5c(-c6c(C)cccc6C)c6ccc7ccc8ccc1c1c8c7c6c6c5c4c3c2c16` | 1 | 1.00 | methyl-only route |
| rhombene5-pentacene | 806304 | `Cc1cccc(C)c1-c1c2ccccc2c(-c2c3cc4c(C)ccc(C)c4cc3c(-c3c4ccccc4c(-c4c(C)cccc4C)c4ccccc34)c3cc4c(C)ccc(C)c4cc23)c2ccccc12` | 1 | 1.00 | methyl + cyclodehydrogenation; C70, complete search over 806k routes |
| triangulene-dimer-direct | 182 | `Cc1cc(-c2cc(C)c(-c3c4ccccc4cc4ccccc34)c(C)c2)cc(C)c1-c1c2ccccc2cc2ccccc12` | 1 (1-2) | 1.00 | methyl route to a non-Kekule product |
| triangulene-dimer-phenylene | 280 | `Cc1cc(-c2ccc(-c3cc(C)c(-c4c5ccccc5cc5ccccc45)c(C)c3)cc2)cc(C)c1-c1c2ccccc2cc2ccccc12` | 1 (1-2) | 1.00 | methyl route to a non-Kekule product |
| hbc-from-hpb | 1229 | `c1ccc(-c2c(-c3ccccc3)c(-c3ccccc3)c(-c3ccccc3)c(-c3ccccc3)c2-c2ccccc2)cc1` | 1 | 1.00 | no positive Au(111) report: solution Scholl benchmark only |

## Forward: literature precursor -> observed product

| case | observed | pass | detail | pass at E5=0.15 / 0.5 |
|---|---|---|---|---|
| 7agnr-dbba | 7-AGNR | True | target rank 1, selectivity 1.00 | True / True |
| 9agnr-dbtp | 9-AGNR | True | target rank 1, selectivity 1.00 | True / True |
| 5agnr-dbp | 5-AGNR (3,9 isomer) | True | target rank 1, selectivity 0.85 | False / True |
| 5agnr-dbp:alt | 5-AGNR (3,10 isomer) | True | target rank 1, selectivity 0.85 | False / True |
| ppp-dbtp-3agnr | poly(para-phenylene) | True | target rank 1, selectivity 1.00 | True / True |
| 6zgnr-monomer1a | 6-ZGNR | True | target rank 1, selectivity 1.00 | True / True |
| 6zgnr-monomer1b-pentagon | 6-ZGNR backbone with fluoranthene-type pentagon at the extra phenyl | True | top product has 4 pentagon(s) per 2 monomer(s); weight of pentagon products 1.00 | True / True |
| 3-1-chgnr-22dbba | (3,1)-chiral GNR, not 7-AGNR | True | top product: chiral (3, 1) ribbon | True / True |
| rhombene4-ovalene | [4]rhombene | True | target rank 1, selectivity 1.00 | True / True |
| rhombene5-pentacene | [5]rhombene | True | target rank 1, selectivity 1.00 | True / True |
| triangulene-dimer-direct | triangulene dimer | True | target rank 1, selectivity 1.00 | True / True |
| triangulene-dimer-phenylene | phenylene-bridged triangulene dimer | True | target rank 1, selectivity 1.00 | True / True |
| hbc-from-hpb | HBC (solution Scholl; no Au(111) report) | True | target rank 1, selectivity 1.00 | True / True |
| extended-clar-goblet-au | on Au(111): demethylation and pentagons, no target (works on Cu(111)) | None | rule set predicts C76H26 with 8 methyl closures, 2 hexagons, 0 pentagons; demethylation is outside the rule set | - / - |
