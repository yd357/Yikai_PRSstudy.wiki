`\documentclass{article}
\usepackage{amsmath}
\usepackage{amsfonts}
\usepackage{amssymb}

\begin{document}

\section*{wMTBLUP (weighted Multi-Trait Summary Statistic BLUP)}

wMTBLUP (weighted Multi-Trait Summary statistic BLUP) is a method that constructs polygenic risk scores by combining GWAS summary statistics across multiple traits for improved prediction accuracy within a single population. The key idea is to derive a weighted index that optimally combines single-trait BLUP (Best Linear Unbiased Prediction) predictors from different traits, leveraging their genetic correlations.

Let \( \widehat{\mathbf{b}}_{\mathrm{BLUP}_k} \) be the BLUP SNP effect estimates for trait \( k \), obtained from individual-level data. The wMTBLUP predictor for a focal trait \( f \) is given by:
\[
\widehat{\mathbf{b}}_{\mathrm{wMT-BLUP}_f} = \sum_{k} w_{k} \widehat{\mathbf{b}}_{\mathrm{BLUP}_k} = \mathbf{w}^T \widehat{\mathbf{b}}_{\mathrm{BLUP}}
\]

Where \( \mathbf{w} \) is the vector of optimal index weights, derived as:
\[
\mathbf{w} = \mathbf{V}_{\mathrm{BLUP}}^{-1} \mathbf{C}_{\mathrm{BLUP}}
\]

Here, \( \mathbf{V}_{\mathrm{BLUP}} \) is the variance-covariance matrix of \( \widehat{\mathbf{b}}_{\mathrm{BLUP}} \), with diagonal elements:
\[
\operatorname{var}(\widehat{\mathbf{b}}_{\mathrm{BLUP}_k}) = \frac{R_{k}^{2}}{M}
\]
and off-diagonal elements capturing genetic correlations \( r_{\mathrm{G}_{k,l}} \):
\[
\operatorname{cov}(\widehat{\mathbf{b}}_{\mathrm{BLUP}_k}, \widehat{\mathbf{b}}_{\mathrm{BLUP}_l}) = \frac{r_{\mathrm{G}_{k,l}} R_{k}^{2} R_{l}^{2}}{h_{k} h_{l} M}
\]

\( \mathbf{C}_{\mathrm{BLUP}} \) is the vector of covariances between \( \mathbf{b}_f \) (true SNP effects for the focal trait) and \( \widehat{\mathbf{b}}_{\mathrm{BLUP}_k} \), with elements:
\[
\operatorname{cov}(\mathbf{b}_f, \widehat{\mathbf{b}}_{\mathrm{BLUP}_k}) = r_{\mathrm{G}_{f,k}} \frac{R_{k}^{2}}{M} \cdot \frac{h_{f}}{h_{k}}
\]

\( r_{\mathrm{G}_{k,l}} \) is the genetic correlation between traits \( k \) and \( l \), \( h_{k}^{2} \) is the SNP heritability of trait \( k \), \( R_{k}^{2} \) is the expected squared correlation between the phenotype and BLUP predictor for trait \( k \), and \( M \) is the number of SNPs.

The wMTBLUP approach overcomes the need for individual-level data across all traits by approximating \( \widehat{\mathbf{b}}_{\mathrm{BLUP}} \) using publicly available GWAS summary statistics \( \widehat{\mathbf{b}}_{\mathrm{OLS}} \) and an independent reference sample to estimate LD (especially 1kg). This yields the summary statistic BLUP (SBLUP) effects:
\[
\widehat{\mathbf{b}}_{\mathrm{SBLUP}_k} = \left[ \mathbf{L} + \mathbf{I}_{M} \frac{\lambda_{k}}{N_{k}} \right]^{-1} \widehat{\mathbf{b}}_{\mathrm{OLS}_k}
\]

Where \( \mathbf{L} \) is the LD correlation matrix from the reference sample, \( \lambda_{k} = M(1 - h_{\mathrm{SNP}_{k}}^{2}) / h_{\mathrm{SNP}_{k}}^{2} \), and \( N_{k} \) is the sample size for trait \( k \).

The wMTBLUP method allows efficient integration of GWAS summary statistics across multiple traits to improve polygenic prediction accuracy within a single population, without requiring individual-level data.

\end{document}
`