---
title: "Uneven sampling hides and creates rules of microbial biogeography"
---

**Ananda Prasad**¹ (ORCID: [0009-0005-1736-8148](https://orcid.org/0009-0005-1736-8148)) and **Angsuman Das**²\* (ORCID: [0000-0001-8146-7697](https://orcid.org/0000-0001-8146-7697))

¹ Department of Zoology, Rajiv Gandhi University, Itanagar, Arunachal Pradesh, India. Email: anandaprasad01@gmail.com\
² Department of Zoology, Pachhunga University College (a constituent college of Mizoram University), Aizawl, Mizoram, India. Email: angsuman.das@rgu.ac.in

\*Corresponding author: Angsuman Das, angsuman.das@rgu.ac.in

## Abstract

Global microbiome surveys draw most of their samples from a few countries and a few large studies, yet the rules of microbial biogeography derived from them are estimated as if every sample were independent. We re-tested ten widely cited rules — four from the Earth Microbiome Project (EMP) flagship paper — in the EMP (23,828 samples, 96 studies) and in 1.67 million amplicon samples from MicrobeAtlas, weighting every sample, every study, every country or every 5° map cell equally, and predicting held-out countries. Four rules held in every dataset and weighting: richness peaks near neutral pH, free-living communities are richer than host-associated ones, similarity decays with distance and herbivore guts are richer than carnivore guts. Two held in only one dataset, two were not supported, and two depended on weighting. The decline of soil Acidobacteria with rising pH was invisible in the standard analysis of all three data sets but appeared after correcting for study imbalance, because acid-loving and alkaline-tolerant Acidobacteria classes cancel out at phylum level. Where rules held, they transferred to unseen countries. Reporting study-balanced estimates alongside sample-weighted ones should become routine in microbial macroecology.

## Introduction

Large compilations of microbial community data have made it possible to look for general rules of microbial biogeography: how richness varies with pH, temperature, latitude and elevation, how composition separates saline from non-saline habitats, and how similarity decays with distance [1–10]. The Earth Microbiome Project (EMP) catalogue was built to make such cross-study comparisons possible with standardised protocols [1, 11], and its flagship analysis reported that richness peaks near neutral pH and at relatively cool temperatures, that host-associated communities are less rich than free-living ones and that communities are nested [1].

These data sets are not evenly sampled. In the EMP release analysed here, 49.7% of samples come from the United States and 70.4% from three countries; in the 1.67 million MicrobeAtlas amplicon samples we analysed, 39.3% of samples with a known country come from the United States. The same skew has been documented for human microbiome data, in which more than 71% of samples with known origin come from Europe, the United States and Canada [12], and has been argued to limit who benefits from microbiome research [13, 14]. Whether it also changes the ecological conclusions drawn from these data has not, to our knowledge, been tested. The EMP authors themselves cautioned that their pH and temperature patterns "should therefore be interpreted with caution" [1] and called for sampling that spans gradients of geography and chemistry more evenly [1].

When samples are clustered within studies and countries, a sample-weighted estimate is dominated by the largest studies. A rule can then appear general when it reflects a few well-sampled settings, or be hidden when large studies with unusual conditions swamp a consistent pattern. We therefore asked, for ten published rules (Table 1), whether the conclusion changes when every study, every country or every 5° map cell contributes equally, whether the result replicates in an independent, much larger compilation (MicrobeAtlas [15]), and whether models fitted on over-sampled countries predict held-out countries. We pre-specified two hypotheses: that at least one published finding changes materially under study- or geography-balanced weighting (H1), and that models fitted on over-sampled regions predict held-out regions worse than cross-validation suggests (H2).

**Table 1. The ten rules re-tested.**

| ID | Rule | Source | Effect measured | Verdict |
|------|----------------------|----------------------|----------------------|--------------------|
| F1 | Richness peaks near neutral pH | Thompson 2017 [1] | Peak of upper-bound richness | Holds everywhere |
| F2 | Richness peaks at ~10 °C | Thompson 2017 [1] | Peak of upper-bound richness | EMP only |
| F3 | Host-associated less rich than free-living | Thompson 2017 [1] | log ratio of mean richness | Holds everywhere |
| F4 | Salinity is the main divider | Lozupone & Knight 2007 [2]; Thompson 2017 [1] | Jaccard separation vs pH and temperature splits | Not supported (as tested) |
| F5 | No latitude gradient in soil richness | Fierer & Jackson 2006 [3] | Slope on absolute latitude | Depends on data set and weighting |
| F6 | Similarity decays with distance | Hanson 2012 [10]; Martiny 2006 [9] | Slope of similarity on log distance | Holds (weaker under grid weighting) |
| F7 | Communities are nested | Thompson 2017 [1] | Prevalence–richness correlation (proxy) | MicrobeAtlas only |
| F8 | Herbivore guts richer than carnivore guts | Ley 2008 [4] | log ratio of mean richness | Holds (MicrobeAtlas; EMP too small) |
| F9 | Acidobacteria rise as soil pH falls | Jones 2009 [7]; Lauber 2009 [8] | Slope of logit share on pH | Hidden under sample weighting; appears after correction |
| F10 | Soil richness falls with elevation | Bryant 2008 [5] | Slope on elevation | Not supported |

## Results

### Two data sets with strong geographic imbalance

The EMP quality-filtered release contains 23,828 samples from 96 studies and 43 countries; the United States, Australia and Germany supply 70.4% (Table 2). After rarefaction to 1,000 reads, MicrobeAtlas provided 1,665,984 amplicon samples from 23,742 projects; 956,833 could be placed in one of 166 countries, 154,612 fell in the ocean and 554,539 had no coordinates. Among located samples, the United States, China and Canada supply 57.9%. At 5,000 reads, 1,545,275 MicrobeAtlas samples remained. Sample sizes per rule range from 935 soil samples with pH in 22 EMP studies to 1.67 million MicrobeAtlas samples (Supplementary Table S1).

**Table 2. Sample imbalance by country.**

| Data set | Samples | Studies | Located in a country | Countries | Top country (share) | Top three (share) |
|--------------------|---------:|---------:|----------:|---------:|--------------|----------------------|
| EMP (QC-filtered, 5,000 reads) | 23,828 | 96 | 23,828 | 43 | United States (49.7%) | United States, Australia, Germany (70.4%) |
| MicrobeAtlas (amplicon, 1,000 reads) | 1,665,984 | 23,742 | 956,833 | 166 | United States (39.3%) | United States, China, Canada (57.9%) |

Shares are of samples located in a country; MicrobeAtlas also has 154,612 ocean samples and 554,539 without coordinates.

### A scorecard of ten rules

Across the 90 comparisons of a re-weighted estimate with its sample-weighted counterpart (10 rules × 3 data sets × 3 weightings), 40 met a pre-specified criterion for a material change, so H1 is supported. Eighteen of those 40 come from F1, F2 and F10, where the Laplace peak fits are unstable or no estimate differs from zero. Fig. 1 summarises each estimate as agreeing with the published rule, contradicting it, or unresolved (95% study-bootstrap interval includes zero). The rules fell into four groups.

![**Figure 1. Scorecard of ten biogeography rules across data sets and weightings.** Rows, rules; columns, data set (EMP; MicrobeAtlas at 1,000 and 5,000 reads) × weighting (every sample, study, country or 5° grid cell equal). Blue ✓, estimate agrees with the published rule; grey ○, 95% study-bootstrap interval includes zero; orange ✗, contradicts the rule. F1/F2 agree if both smoothed peak measures lie within 1 pH unit of 7 or 5 °C of 10 (cell text: range of the two peaks); F4 agrees if salinity separates communities more than both pH and temperature (cell text: ratio); F5, a null claim, agrees if the interval includes zero. Other cell text: point estimate.](../results/figures/fig1_scorecard.png){width=100%}

**Rules that hold everywhere (F1, F3) or almost everywhere (F6, F8).** Richness peaked near neutral pH in every data set and weighting: the two smoothed upper-bound peak measures lay between pH 6.2 and 7.7 in all 12 cases. The Laplace upper-bound fit used in the original paper was unstable — in MicrobeAtlas at 5,000 reads with study weighting its mode fell at pH 0.4 — which is why the smoothed measures added in protocol v0.6 were used for interpretation. Free-living communities were richer than host-associated ones in all 12 cases, with log richness ratios from 0.16 to 1.12; the size of the difference depended on weighting and read depth but its direction did not. Community similarity decayed with log distance in every case (slopes −0.008 to −0.043 per log10 km), although under grid weighting in MicrobeAtlas the interval reached zero. Herbivore guts were richer than carnivore guts in MicrobeAtlas under every weighting (log ratio 0.58–1.03, i.e. 1.8–2.8-fold); the EMP has too few carnivore samples (128) to resolve this, and its interval included zero in three of four weightings.

**Rules that hold in one data set only (F2, F7).** In the EMP, all three peak measures placed maximal richness at 6–12 °C under every weighting, reproducing the published optimum of about 10 °C. In MicrobeAtlas the measures disagreed widely (5–112 °C) and no stable peak emerged; only one of eight MicrobeAtlas cells met our agreement criterion. Part of this difference may reflect the sample set: 24% of MicrobeAtlas amplicon samples with a temperature value are host-associated, whereas the published claim concerns non-host-associated samples. The prevalence signature of nestedness — poorer communities holding mainly widespread taxa — was strong in MicrobeAtlas under all weightings (weighted correlation −0.28 to −0.70), but in the EMP it weakened from −0.40 to −0.04, with an interval including zero, under country weighting.

**Rules not supported (F4, F10).** Salinity did not separate EMP communities more strongly than our pH or temperature contrasts under any weighting: its separation was 0.56–0.74 times the larger of the other two. In MicrobeAtlas the ranking flipped with weighting, from 0.15 to 1.93. Because our pH and temperature contrasts were moderate splits rather than the extremes compared by Lozupone and Knight [2], this tests whether salinity is the strongest of three pre-defined binary splits, not their original claim. Soil richness showed no consistent elevation gradient: no estimate in any data set or weighting excluded zero, and the sign changed with weighting, in line with later work that found no elevational gradient in bacterial diversity [6] rather than with the original report [5].

**Rules that depend on weighting (F5, F9).** Fierer and Jackson reported that soil bacterial diversity "was unrelated to … latitude" [3]. In the EMP, soil richness fell with absolute latitude under sample, country and grid weighting (−68 tag sequences per 10°, 95% CI −133 to −11, sample-weighted), though not significantly under study weighting (−43, 95% CI −85 to +3), consistent with the weak latitudinal trend reported in the EMP paper itself [1]. In MicrobeAtlas there was no gradient under sample, study or grid weighting, whereas country weighting produced a significant positive gradient (+2.5 and +7.9 OTUs per 10° at 1,000 and 5,000 reads; study weighting gave −2.7, 95% CI −5.9 to +0.3, at 5,000 reads). The Acidobacteria–pH relationship is examined next.

### A soil rule hidden by study imbalance

The relative abundance of Acidobacteria is a textbook correlate of soil pH (R = −0.80 in a continental survey [7]). In the standard, sample-weighted analysis this slope was not significant in any of the three data sets; in the EMP it was even slightly positive (0.12, 95% CI −0.32 to 0.26) (Fig. 2a). With study weighting it turned negative in all three data sets and was significant in both MicrobeAtlas data sets (−0.16 and −0.18), while in the EMP its 95% interval barely included zero (−0.23, 95% CI −0.53 to +0.0004); with grid weighting it was significantly negative in the EMP and in MicrobeAtlas at 5,000 reads. A mixed model with a random intercept per study, without any weighting, recovered a negative slope in all three data sets (EMP −0.29, 95% CI −0.38 to −0.21; MicrobeAtlas −0.10 and −0.09). No single country drove the sample-weighted null: dropping any one country never made the slope significant (dropping Antarctica in the EMP turned the point estimate slightly negative, −0.006, but not significant).

The cancellation is visible below phylum level (Fig. 2b). In EMP soils, *Acidobacteriia*, DA052 and *Solibacteres* declined as pH rose under both sample and grid weighting, whereas *Chloracidobacteria* — the most abundant class, 6.2% of reads — increased (slope 0.90, 95% CI 0.60 to 1.07, sample-weighted). Summed at phylum level, these opposing responses cancel when the sample set is dominated by a few large studies, and the expected negative relationship appears only once study differences are accounted for. This class-level test could not be repeated in MicrobeAtlas, where Acidobacteria made up only 1.6–1.7% of soil reads (EMP 19.2%) because many MicrobeAtlas OTUs lack a phylum label, and no class reached the 1% abundance threshold.

![**Figure 2. The soil Acidobacteria–pH relationship is hidden by study imbalance.** **a**, Slope of logit(Acidobacteria relative abundance) on soil pH (95% study-bootstrap intervals) under four weightings and in a mixed model with a random intercept per study (diamonds), in three data sets. Blue, significant in the published (negative) direction; grey, interval includes zero. **b**, The same slope for Acidobacteria classes in EMP soils (≥ 1% mean abundance) under sample (circles) and grid (squares) weighting; orange, significant positive.](../results/figures/fig2_f9_acidobacteria.png){width=100%}

### Rules that hold transfer to unseen countries

Leave-one-country-out prediction never met the pre-specified failure rule (held-out error more than 1.5 times the cross-validation error in at least one-third of countries) (Fig. 3), so H2 is not supported. For F5, F9 and F10, no tested country exceeded 1.5 in any data set (0 of 5–50 countries per test). For F1–F3, isolated countries did: in the EMP temperature model, Australia (1,559 samples) was predicted 2.8 times worse than cross-validation suggested, and Spain (pH) and Antarctica (temperature) exceeded the threshold in MicrobeAtlas. These are single-country failures, not the systematic failure H2 anticipated.

![**Figure 3. Rules transfer to held-out countries.** Ratio of held-out-country prediction error to 10-fold cross-validation error. Orange line, failure threshold (1.5); a rule fails if one-third of countries exceed it. Circles, every tested country (F1–F3, protocol v0.3/v0.4 runs); diamonds, the five worst countries (F5, F9, F10, v0.6 runs; only these were stored). Right, countries above threshold / countries tested. Values above 3 are drawn at the axis edge.](../results/figures/fig3_transfer.png){width=85%}

## Discussion

Sampling imbalance did not overturn most of what the EMP taught about microbial biogeography. The neutral-pH richness optimum, the richness advantage of free-living over host-associated communities, the decay of similarity with distance and the richness of herbivore guts survive study, country and grid weighting in two independent compilations that differ in sequencing processing, taxonomic resolution and size by two orders of magnitude. That is useful: it identifies which rules can be taught as general.

The weighting-dependent rules carry the more important message. The Acidobacteria–pH relationship, among the most reproducible single-taxon relationships in soil microbiology [7, 8], was undetectable in the standard analysis of three data sets and recovered in MicrobeAtlas when each study counted equally and in all three data sets when study was modelled as a random effect (with the EMP study-weighted interval barely crossing zero). The mechanism we found — opposing class-level responses cancelling at phylum level, with large studies tipping the balance — is a form of aggregation bias that standard global analyses would not flag. The latitude result shows the converse risk: in MicrobeAtlas, country weighting produced a significant positive gradient from data in which the sample-weighted analysis found none, whereas study weighting leaned negative without reaching significance. A rule whose sign depends on how studies are weighted should not be reported as a global pattern in either direction.

Three rules did not replicate as stated. For temperature, the EMP's cool optimum was stable across weightings within the EMP but did not reappear in MicrobeAtlas; whether this reflects host-associated samples in the MicrobeAtlas temperature set, different habitat composition, or a pattern specific to the EMP's studies remains to be tested. Salinity was not the strongest of our three contrasts, but our contrasts differ from the original comparison of salinity with extremes of pH and temperature [2]. The elevation rule had little support in either data set, consistent with the mixed record in the literature [5, 6].

Our analysis builds on balancing steps the EMP authors already used: their nestedness test used a subset "with even representation across environments and studies" and their latitude analysis included study as a random effect [1]. We extend that logic to all rules, to a second data set and to transfer tests. MicrobeAtlas [15] makes this kind of replication possible at a scale the EMP could not reach, but it inherits a stronger geographic skew and coarser metadata.

**Practical recommendation.** Global microbiome analyses should report, alongside the sample-weighted estimate, a study-balanced estimate (or a model with study as a random effect) and a geography-balanced estimate, and should flag rules whose sign or significance depends on the choice.

### Limitations

1. **First-pass analysis.** All analyses were run once by an AI agent under a pre-registered, amended protocol and have not been independently re-run or code-reviewed by a person.
2. **MicrobeAtlas phylum-label gap.** Acidobacteria account for 1.6–1.7% of MicrobeAtlas soil reads versus 19% in the EMP, because many OTUs lack a phylum assignment. F9 in MicrobeAtlas therefore rests on the labelled fraction, and the class-level explanation could be tested only in the EMP.
3. **Bootstrap limitation for pair statistics.** For pair-based effects (F4, F6) we resampled projects, which over-weights within-project pairs; in MicrobeAtlas the sample-weighted F6 estimate (−0.0104 at 1,000 reads) lies just outside its own interval (−0.0148 to −0.0111). Directions are not in doubt, but intervals for F4 and F6 should be read as approximate.
4. **Proxy tests.** F7 uses a prevalence–richness correlation at tag-sequence/OTU level, not the NODF statistic at phylum to order level used in the original paper [1]; F4 uses moderate rather than extreme pH and temperature contrasts; F10's source [5] may concern Acidobacteria rather than all bacteria (to be confirmed).
5. **Sample sets.** The MicrobeAtlas F1/F2 sets include host-associated samples, whereas the published claim concerns non-host-associated samples; the free-living-only sensitivity analysis planned in protocol v0.4 is not in the final tables.
6. **Transfer tests are weak for single-predictor models.** For F5, F9 and F10 the transfer model contains only the rule's predictor; when the predictor explains little variance, held-out and cross-validated errors are both dominated by residual variance and will be similar. F1–F3 transfer used earlier protocol versions (v0.3/v0.4) with habitat terms. Only the five worst countries were stored for the v0.6 tests.
7. **Countries from coordinates.** MicrobeAtlas countries were assigned from coordinates at 1:110m resolution, with ocean samples pooled as one group and 33% of samples lacking coordinates; country counts in Supplementary Table S1 include the ocean group.
8. **Rarefaction and taxonomic units differ** between data sets (Deblur 90-bp tag sequences vs 97% OTUs), so effect sizes are comparable in direction, not magnitude.

## Methods

### Protocol

The question, hypotheses, weighting schemes, decision rules and main figure were fixed in a version-controlled protocol (`docs/N1_protocol.md` in the code repository) before the first analysis. Five dated amendments (v0.2–v0.6) matched the sample sets to the published counts (v0.2–v0.3), added MicrobeAtlas (v0.4), added F4–F10 and a read-depth check (v0.5), and added steadier peak measures, bias-corrected intervals, the F9 deep-dive (mixed model and class-level follow-up analyses added after the earlier results were seen) and transfer tests for F5, F9 and F10 (v0.6). The v0.6 results are the primary results; earlier runs are kept in the repository as the record. Secondary data only: no samples were collected.

### Data

**EMP.** Release 1 (downloaded 21 Nov 2026 from `ftp://ftp.microbio.me/emp/release1/`): QC-filtered mapping file and the Deblur [16] 90-bp table rarefied to 5,000 reads per sample (23,828 samples), the table used for the published diversity analyses [1]. Richness is the number of observed tag sequences.

**MicrobeAtlas.** MAPv3 downloads (21 Nov 2026, `https://microbeatlas.org/downloads/`; MAPseq [17] v1.2.6): 97% OTU table of non-transcriptomic samples with ≥ 1,000 SSU reads and ≥ 20 OTUs, sample measurements (pH, temperature, altitude), coordinates, environment labels, technology and project [15]. Every sample was rarefied to 1,000 reads, and samples with ≥ 5,000 reads also to 5,000 reads, with a fixed seed. The main analysis used amplicon samples only. "Study" is the MicrobeAtlas project. Countries were assigned from coordinates using Natural Earth admin-0 boundaries at 1:110m; points outside any country were grouped as "ocean". Samples without coordinates were treated as a single country and a single grid cell.

### Rules and effect measures

Each rule's source wording and location are given in Table 1 and, verbatim, in `docs/findings.md` of the code repository. F1, F2: upper bound on richness against pH (bins of 0.5 pH units) or temperature (2 °C), using the weighted 99th percentile in bins with ≥ 20 samples from ≥ 3 studies; peak = mode of a Laplace fit, plus the argmax of the three-bin moving average of the weighted 99th and 95th percentiles (v0.6). F3: log ratio of mean richness, free-living to host-associated (EMPO level 1; MicrobeAtlas top-level environment). F4: separation D = mean between-class minus mean within-class Jaccard distance from 100,000 random pairs of free-living samples, for saline vs non-saline, pH < 6.5 vs > 7.5 and < 15 vs > 25 °C. F5, F10: weighted slope of soil richness on absolute latitude (per 10°) or elevation (per 1,000 m). F6: weighted slope of Jaccard similarity on log10(distance + 1 km) for 100,000 within-habitat pairs. F7: weighted correlation between log richness and the mean within-habitat prevalence of a sample's taxa. F8: log ratio of mean richness, herbivore to carnivore mammal gut (omnivores excluded; species lists in the analysis code). F9: weighted slope of logit(Acidobacteria relative abundance) on soil pH, with shares clipped to 0.001–0.999.

### Weighting schemes

S0, every sample weight 1 (as published); S1, 1/(samples in its study); S2, 1/(samples in its country); S3, 1/(samples in its 5° × 5° cell). Pair-based effects used the product of the two samples' weights.

### Uncertainty and decision rules

95% intervals are percentiles of 1,000 study (project) bootstrap resamples, with bias-corrected percentile intervals [18] as a sensitivity check. A re-weighted estimate counted as materially changed if it flipped sign, if its interval included zero when the S0 interval did not, or if it changed by more than 50% (F1/F2: peak shift > 0.5 pH or 5 °C; F4: the salinity ranking flipped; F5: whether the interval includes zero changed). For Fig. 1, each estimate was additionally classified as agreeing with, contradicting or not resolving the published rule.

### F9 deep-dive

Drop-one-country refits of the S0 slope (countries with ≥ 30 samples), class-level slopes for Acidobacteria classes with ≥ 1% mean relative abundance, and a linear mixed model of logit share on pH with a random intercept per study, fitted with statsmodels [19] (200 study bootstraps for the deep-dive intervals). The class-level slopes and linear mixed model were added as follow-up analyses after the earlier results were seen.

### Transfer tests

Leave-one-country-out prediction compared with 10-fold cross-validation [20], for countries with ≥ 30 (EMP) or ≥ 200 (MicrobeAtlas) samples. The pooled "ocean" group was counted as a country in the transfer tests. Transfer fails if held-out error exceeds 1.5 times cross-validation error in at least one-third of countries. F1–F3 (v0.3/v0.4) used richness ~ habitat + covariate + covariate²; F5, F9 and F10 (v0.6) used the rule's predictor only.

### Software

Python 3 with NumPy, pandas, SciPy, statsmodels [19], h5py, shapely and matplotlib; exact versions in `requirements.txt`. Every result can be regenerated with the commands listed in the repository README.

## Data availability

EMP release 1 and MicrobeAtlas MAPv3 are available from the sources described above. Selected metadata and derived summary results are included in the project repository; large source and derived per-sample tables are not included. An archival deposit and DOI remain to be arranged.

## Code availability

Analysis scripts and instructions are available at https://github.com/Angsumi/sampling-imbalance-biogeography. An archival code DOI remains to be arranged.

## Acknowledgements

We thank the EMP and MicrobeAtlas teams and the hundreds of investigators who made their data public. [Further acknowledgements to be completed by the authors.]

## Author contributions

[To be completed by the authors.] An AI agent (Claude, Anthropic) ran the analyses and drafted the manuscript under the authors' direction.

## Funding

[To be completed by the authors.]

## Competing interests

[To be completed by the authors.]

## References

1. Thompson LR, Sanders JG, McDonald D, Amir A, Ladau J, Locey KJ, et al. A communal catalogue reveals Earth's multiscale microbial diversity. *Nature* 2017;551:457–463. doi:10.1038/nature24621
2. Lozupone CA, Knight R. Global patterns in bacterial diversity. *Proc Natl Acad Sci USA* 2007;104:11436–11440. doi:10.1073/pnas.0611525104
3. Fierer N, Jackson RB. The diversity and biogeography of soil bacterial communities. *Proc Natl Acad Sci USA* 2006;103:626–631. doi:10.1073/pnas.0507535103
4. Ley RE, Hamady M, Lozupone C, Turnbaugh PJ, Ramey RR, Bircher JS, et al. Evolution of mammals and their gut microbes. *Science* 2008;320:1647–1651. doi:10.1126/science.1155725
5. Bryant JA, Lamanna C, Morlon H, Kerkhoff AJ, Enquist BJ, Green JL. Microbes on mountainsides: contrasting elevational patterns of bacterial and plant diversity. *Proc Natl Acad Sci USA* 2008;105 Suppl 1:11505–11511. doi:10.1073/pnas.0801920105
6. Fierer N, McCain CM, Meir P, Zimmermann M, Rapp JM, Silman MR, et al. Microbes do not follow the elevational diversity patterns of plants and animals. *Ecology* 2011;92:797–804. doi:10.1890/10-1170.1
7. Jones RT, Robeson MS, Lauber CL, Hamady M, Knight R, Fierer N. A comprehensive survey of soil acidobacterial diversity using pyrosequencing and clone library analyses. *ISME J* 2009;3:442–453. doi:10.1038/ismej.2008.127
8. Lauber CL, Hamady M, Knight R, Fierer N. Pyrosequencing-based assessment of soil pH as a predictor of soil bacterial community structure at the continental scale. *Appl Environ Microbiol* 2009;75:5111–5120. doi:10.1128/AEM.00335-09
9. Martiny JBH, Bohannan BJM, Brown JH, Colwell RK, Fuhrman JA, Green JL, et al. Microbial biogeography: putting microorganisms on the map. *Nat Rev Microbiol* 2006;4:102–112. doi:10.1038/nrmicro1341
10. Hanson CA, Fuhrman JA, Horner-Devine MC, Martiny JBH. Beyond biogeographic patterns: processes shaping the microbial landscape. *Nat Rev Microbiol* 2012;10:497–506. doi:10.1038/nrmicro2795
11. Gilbert JA, Jansson JK, Knight R. The Earth Microbiome project: successes and aspirations. *BMC Biol* 2014;12:69. doi:10.1186/s12915-014-0069-1
12. Abdill RJ, Adamowicz EM, Blekhman R. Public human microbiome data are dominated by highly developed countries. *PLoS Biol* 2022;20:e3001536. doi:10.1371/journal.pbio.3001536
13. Blake KS. Missing microbiomes: global underrepresentation restricts who research will benefit. *J Clin Invest* 2024;134:e183884. doi:10.1172/JCI183884
14. Van Daele W, Tito Tadeo RY, Perera J, Tshokey T, et al. Toward ethical human microbiome research: improving health through radical interdisciplinary and intercultural co-laboration. *Microbiome* 2026;14:107. doi:10.1186/s40168-026-02340-w
15. Matias Rodrigues JF, Tackmann J, Malfertheiner L, Patsch D, Perez-Molphe-Montoya E, Näpflin N, et al. The MicrobeAtlas database: global trends and insights into Earth's microbial ecosystems. *Cell* 2026;189:2092–2107.e17. doi:10.1016/j.cell.2026.01.021
16. Amir A, McDonald D, Navas-Molina JA, Kopylova E, Morton JT, Zech Xu Z, et al. Deblur rapidly resolves single-nucleotide community sequence patterns. *mSystems* 2017;2:e00191-16. doi:10.1128/mSystems.00191-16
17. Matias Rodrigues JF, Schmidt TSB, Tackmann J, von Mering C. MAPseq: highly efficient k-mer search with confidence estimates, for rRNA sequence analysis. *Bioinformatics* 2017;33:3808–3810. doi:10.1093/bioinformatics/btx517
18. Efron B. Better bootstrap confidence intervals. *J Am Stat Assoc* 1987;82:171–185. doi:10.1080/01621459.1987.10478410
19. Seabold S, Perktold J. Statsmodels: econometric and statistical modeling with Python. *Proc 9th Python in Science Conf* 2010:92–96. doi:10.25080/Majora-92bf1922-011
20. Roberts DR, Bahn V, Ciuti S, Boyce MS, Elith J, Guillera-Arroita G, et al. Cross-validation strategies for data with temporal, spatial, hierarchical, or phylogenetic structure. *Ecography* 2017;40:913–929. doi:10.1111/ecog.02881

## Supplementary Information

![**Supplementary Figure S1. All estimates with 95% intervals.** F1/F2 show the Laplace-mode peak, whose intervals are clipped for display; F4 shows the salinity separation D, coloured by the salinity ranking.](../results/figures/figS1_forest_all.png){width=90%}

**Supplementary Table S1. Samples, studies and countries per rule and data set** (sample-weighted, S0, analyses). EMP at 5,000 reads; MicrobeAtlas at 1,000 and 5,000 reads. MicrobeAtlas country counts include the pooled ocean group.

| Rule | EMP n | EMP studies | EMP countries | MA 1k n | MA 1k studies | MA 1k countries | MA 5k n | MA 5k studies | MA 5k countries |
|-----|------:|-------:|---------:|----------:|-------:|---------:|----------:|-------:|---------:|
| F1 | 3,986 | 34 | 18 | 43,890 | 571 | 82 | 38,516 | 554 | 75 |
| F2 | 6,976 | 22 | 11 | 54,021 | 778 | 80 | 49,123 | 760 | 80 |
| F3 | 23,828 | 96 | 43 | 1,342,615 | 18,618 | 157 | 1,244,711 | 18,102 | 157 |
| F4 | 12,467 | 72 | 32 | 174,477 | 6,131 | 130 | 167,317 | 5,969 | 126 |
| F5 | 4,277 | 42 | 21 | 165,528 | 2,956 | 116 | 151,151 | 2,828 | 115 |
| F6 | 22,649 | 96 | 43 | 176,190 | 10,205 | 157 | 174,536 | 10,009 | 151 |
| F7 | 23,828 | 96 | 43 | 1,665,832 | 23,737 | 167 | 1,545,125 | 23,099 | 166 |
| F8 | 2,740 | 7 | 10 | 17,079 | 273 | 30 | 15,729 | 272 | 30 |
| F9 | 935 | 22 | 12 | 19,114 | 224 | 64 | 16,521 | 212 | 54 |
| F10 | 4,273 | 42 | 21 | 12,557 | 95 | 35 | 11,145 | 85 | 30 |
