# Replaying the search

Run `python3 -B -O verify_search.py` with Python 3.10 or newer. This prints the subset counts, attaining sets, both full regularised rows and each witness's candidate scores. The directed tests stay active under Python optimisation.

The directory `upstream/` contains original sources from version 0.1.0-candidate of the Evidence Press release *Linear-time discovery-matrix rows for every fixed product order* (<https://doi.org/10.5281/zenodo.24727669>), unchanged. Their SHA-256 hashes match that release's tagged files and are checked at replay. The upstream MIT licence is included. The two pure-order search APIs accept a single degree. The rectangular mixture entry point was supplied by that release in `extensions.py` and is called directly. For total size the checker transcribes the released sentinel convention, long domain, short scan and regularisation, and calls the unchanged upstream SMAWK routine. The oracle alone is changed to score each list by the specified mixture, following the source's componentwise short-list rule. On both witnesses we also checked that the port at pure orders one, two and three reproduced the original public total-size API.

The tests compare the upstream exhaustive all-subsets routine with an independent combinations-based enumeration filtered by the defining eligibility criterion. Repeated values represent distinct labelled hypotheses. A tie in the input ranking is resolved in the displayed order.

Small total-size witness: of the 16 eligible sets at (r,j)=(2,0) the unique minimiser is {1,2,5,6}. Column 4 is eliminated when the first core ranks column 5 above it; the final selected bottom column is 6. The rectangular variant scans these short cores and is exact on this example.

Rectangular witness: of the 64 eligible sets at (4,0) the unique minimiser is {1,2,3,4,6,7,8,9,10}. Columns are tail counts. With just two searched rows, the first decreases strictly through column 6, so reduction retains only column 6. The bottom row minimises at column 5. The total-size search is exact on this witness.
