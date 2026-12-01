# 1KCP SV matching and cis-eQTL evidence

Match candidate SVs to the 1KCP catalog before retrieving peripheral-blood cis-eQTL statistics. Truvari matches are supplemented by inspection of alternative representations using SV length and breakpoint differences <100 bp, with candidate and 1KCP IDs retained explicitly.

The three supplied scripts benchmark SVs, recover alternatively represented records and extract associated eQTL entries. Inputs are coordinate-harmonized candidate/1KCP VCFs and nominal/significant [association tables](https://yanglab.westlake.edu.cn/1kcp/eqtls); outputs are ID mappings, SV matches and variant–gene associations.

For reporting, nominal evidence is P <0.05. Significant cis-eVariants require eGene q <0.05 and the variant–gene P value below the gene-specific 1KCP nominal threshold. Count each candidate SV once. The revised enrichment compares significant eVariants among nominally associated candidates with 10,000 equally sized random sets from nominally associated non-candidates. The supplied matching/extraction scripts do not implement that full enrichment summary.
