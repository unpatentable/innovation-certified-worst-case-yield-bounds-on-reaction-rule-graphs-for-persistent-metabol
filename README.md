# Certified Worst-Case Yield Bounds on Reaction-Rule Graphs for Persistent Metabolite Watchlists

> **Note:** This README is an ultra-condensed summary of the research reports published by Unpatentable.org. To view the full innovation documentation and explore the complete research, use the links at the bottom of this document.

**Domain:** [Physical Sciences & Materials](https://unpatentable.org/innovation/?domain=physical-sciences-materials)
**Subdomain:** [Computational Chemistry](https://unpatentable.org/innovation/?domain=physical-sciences-materials&subdomain=computational-chemistry)

---

### Why We Invented This Technology
Chemicals are registered and regulated as parent molecules, but people drink their transformation products (TPs). Pesticide makers model the parent, water utilities monitor only listed analytes, regulators act only after someone happens to find a TP, and academic screening finds them years late. A 2025 French national campaign found the chlorothalonil TP R471811 in 57% of tap-water samples, with 34% above the 0.1 µg/L limit, and treatment plants removed little; Swiss groundwater work found it in every sample, 52% above the standard. Both countries had already banned the parent, and France had no prior monitoring of this TP. Those who suffer are the tens of millions of people on agricultural-catchment or small rural supplies (my estimate, not a measured headcount), plus farm communities such as Costa Rican pregnant women with measurable serum levels of a chlorothalonil TP. The harm is chronic low-dose exposure to compounds with no toxicity data, and utilities and ratepayers bear costly treatment retrofits after the fact. Open quantum-chemical and machine-learned reaction prediction can now enumerate likely TPs, their persistence, mobility, mass-spectral signatures and treatability before a chemical is sold, which no single institution is mandated or paid to do.

### The Innovation
## Abstract
CERT-TP is a computational method that outputs, for every registered chemical used in a catchment, a short list of transformation products (TPs) with a guaranteed minimum formation yield. Pathway predictors rank TPs by point probabilities. CERT-TP instead assigns each predicted reaction a rate interval, adds explicit slack sinks for bound residues and unknown reactions, and solves an adversarial minimisation exactly by a greedy dynamic programme over the reaction graph. A TP is "certified" only if its yield, lifetime and mobility clear regulatory thresholds under the worst admissible rate assignment. Each result ships with a machine-checkable witness, so utilities and regulators can audit it without owning the model.

## Background & Prior Work
Rule-based predictors such as enviPath and EAWAG-PPS expand a parent into candidate TPs scored by learned probabilities ([enviPath 2024 update](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11304562/)). Evaluation work treats these pathways as graphs but scores by depth-weighted recovery, not structural guarantees ([Tam et al. 2021](https://link.springer.com/article/10.1186/s13321-021-00543-x)). Regulatory fate modelling uses fitted formation fractions from dossier studies, and a 2021 review notes that formation-side uncertainty is largely unquantified ([Frontiers review](https://www.frontiersin.org/journals/environmental-science/articles/10.3389/fenvs.2021.717738/full)). Suspect screening relies mostly on registrant-declared TPs ([Kiefer et al. 2019](https://www.eawag.ch/fileadmin/user_upload/tx_userprofiles/upload/kieferka/Kiefer_et_al_2019_NewRelevantPesticideTPsGroundwater_AcceptedManuscript_02.pdf)).

Set-based interval analysis exists for uncertain biochemical networks ([Robustness Analysis for Uncertain Biochemical Networks](https://www.researchgate.net/publication/268237684_Robustness_Analysis_Prediction_and_Estimation_for_Uncertain_Biochemical_Networks)), and interval Markov chains are established in probabilistic model checking. Neither has been applied to rule-generated environmental transformation graphs. CERT-TP differs by producing exact worst-case yield bounds with open-world slack, witness certificates and catchment-level aggregation across parents.

## Competitive Landscape & Strategic Edge
Existing tools include enviPath, BioTransformer, EPA's Chemical Transformation Simulator, the QSAR suites OPERA and VEGA, and screening software such as patRoon. All of them emit long, unranked or probability-ranked candidate lists. A small utility cannot act on hundreds of suspects without reference standards. Registrants model parents, and regulators wait for monitoring hits. The shared blind spot is treating yield prediction as a point-estimation problem that needs better machine learning. Many notorious TPs are structurally obligate: nearly every degradation route passes through them. That property can be proven from graph topology and coarse rate bounds, with no accurate kinetics required. CERT-TP exploits this, converting weak predictions into a few defensible, auditable claims.

## Core Concept
**Graph.** For each parent, reaction rules are applied recursively to build a bipartite species–reaction graph. Suitable open rule sets are the enviPath/EAWAG-BBD biotic rules plus abiotic hydrolysis, reduction and photolysis libraries. Species are hash-consed by standard InChIKey, so identical TPs from different parents collapse into one node. Graphs of all parents used in a catchment are merged into one union graph. Each reaction r from species u carries a first-order rate interval [l_r, h_r] in d⁻¹ and stoichiometric product counts ν_rc. Every species also receives three slack reactions with l = 0:

- a non-extractable-residue sink,
- an "unknown reaction" sink representing rule-set incompleteness,
- a frontier sink for unexpanded children.

Default slack upper bounds of 0.001–0.003 d⁻¹ are estimates, to be calibrated on held-out pathways.

**Interval sources.**
- Parents: DT50 ranges and measured formation-fraction ranges from public registration dossiers.
- Predicted nodes: per-rule quantiles (5th–95th) mined from curated half-life collections such as enviPath's soil and sludge packages, with a wide default (for example 10⁻⁴–1 d⁻¹) where no data exist.
- Only ratios of rates matter for yields. Absolute scale matters only for the target's own lifetime.
- All intervals live in a versioned public "assumption ledger".

**Exact worst-case yield.** For target v, define R(u,v) as moles of v formed per mole of u. Set R(v,v) = 1 and R(sink,v) = 0. For other species:

R(u,v) = Σ_r k_r·S_r / Σ_r k_r, with S_r = Σ_c ν_rc·R(c,v), k_r ∈ [l_r, h_r].

R is linear-fractional in each k_r and monotone in each child value. The global minimum is therefore reached by processing species in reverse topological order and solving one local problem per species:

1. Start with all k_r = l_r and compute ρ = Σl_r·S_r / Σl_r.
2. Visit reactions in ascending S_r.
3. While S_r < ρ, raise k_r to h_r and update ρ.
4. Stop at the first S_r ≥ ρ, giving R_min(u,v) = ρ.

Slack reactions have S = 0, so they are always raised to their maximum. One pass costs O(E log d) for E reactions and maximum out-degree d. Because every ancestor benefits from minimising every descendant, one extreme-point assignment minimises R(u,v) for all u at once. Multi-parent load is therefore exact: L_min(v) = Σ_p U_p·R_min(p,v), with U_p the annual molar use of parent p. Swapping the greedy direction gives R_max.

Illustration, not data: a parent with one modelled route to A at [0.01, 0.1] d⁻¹ and two slack sinks capped at 0.002 d⁻¹ gives R_min = 0.01/0.014 ≈ 0.71. If slack is zero and every route passes through A, R_min = 1. This recovers the classical graph dominator as a special case.

**Cycles, truncation, class targets.**
- Reversible steps create cycles. Strongly connected components are found with Tarjan's algorithm, and the same greedy step is iterated to a fixed point inside each component. This is value iteration as used for interval Markov chains.
- Expansion is best-first on a priority queue keyed by an upper bound on mass reaching each node: G_ub(c) = Σ G_ub(u)·h_r/(h_r + Σ_{r'≠r} l_r'). Expansion stops when G_ub falls below 0.5%.
- Unexpanded mass flows to the frontier sink, so lower bounds stay valid at any truncation depth. The algorithm is anytime and sound.
- A target may be a set T of species sharing a recalcitrant moiety, for example a trichlorinated benzenesulfonate core or a CF₃ group. This yields class-level certificates that map onto shared diagnostic fragments or isotope patterns.

**Certified exposure index.** The minimum lifetime is τ_min(v) = 1/Σh_out(v). The steady-state inventory lower bound is I_min(v) = τ_min(v)·L_min(v) in moles, which is flux times residence time. Default tiers, with threshold values as recalled from EU rules and to be verified:

- *Certified*: R_min ≥ 0.10 from at least one parent (the EU relevance threshold), Σh_out ≤ ln2/120 d⁻¹, and the upper end of the predicted log Koc interval below 3.
- *Possible*: fails Certified, but R_max ≥ 0.10.
- *Excluded*: R_max < 0.10.

**Certificate and outputs.** Each certified TP ships as a JSON witness containing the graph hash, ledger version, extreme-point assignment and R_min. An independent verifier of roughly 200 lines recomputes R in one pass and checks local optimality. The condition is that reactions set to h have S ≤ ρ and those set to l have S ≥ ρ, which implies global optimality by induction. A sensitivity pass lists "breaker edges", the intervals whose widening would void the certificate, ranked by the cost of the lab incubation that would test them. The utility-facing product is a catchment card of at most 20 certified TPs or TP classes, with formula, exact mass, expected adducts and isotope pattern.

## Physics & Logical Feasibility
The method assumes concentration-independent branching, as in the single-first-order kinetics that are standard in regulatory fate assessment. The bound also holds for rates that vary in time or space within their intervals. The set of branching vectors generated by a box of rates is convex, because perspective maps preserve convexity, so any time-averaged branching vector is still bounded by the greedy optimum. Mass balance is conserved: every mole leaving a species enters modelled products or an explicit sink. Stoichiometric yields above one, such as two identical fragments, are handled by ν_rc. Correlated rates, which were reported in the [ETH thesis](https://www.research-collection.ethz.ch/server/api/core/bitstreams/067e773f-02e2-479e-a59e-4fb0a759a961/content) found by search, lie inside the box, so bounds stay valid but looser. The critical prerequisite is that true rates lie within ledger intervals. Certificates are conditional on the ledger, not absolute. Laptop-scale runtime is an estimate based on roughly 10³ gated targets and 10⁵ reactions.

## Implementation Readiness & Key Constraints
- **Months 0–6:** graph builder on RDKit with open rule sets, the interval ledger from public half-life data, and the DP and verifier.
- **Months 6–12:** a time-split retrospective test. The ledger is frozen at dates preceding the first monitoring reports of known TPs, including chlorothalonil sulfonic acids, desphenyl-chloridazon, chloroacetanilide ESA/OXA acids, 2,6-dichlorobenzamide, N,N-dimethylsulfamide and trifluoroacetate. The test measures how many land in Certified or Possible and how long the lists are. No results are claimed here.
- **Months 12–24:** prospective cards for three to five rural catchments, with high-resolution mass spectrometry confirmation at a partner laboratory.

Estimated budget is under $450,000: two staff for two years, about $60,000 of analytics and about $30,000 of standards.

The main constraints are rule coverage and data. Glutathione-derived sulfonation, which produces sulfonic-acid TPs, may be missing from microbial rule sets and need added rules. Half-life data for intermediates are sparse. Catchment usage data are also needed.

## Utility & Purpose
The method gives the unowned question "what does this chemical become, and will it reach wells?" a defensible, low-cost answer before monitoring finds it. Rural utilities receive a short watchlist they can hand to a contract laboratory instead of an unaffordable non-target campaign. Regulators receive auditable evidence strong enough to request a specific study, because the certificate names the exact assumptions that would have to be false. Farm communities and advisors can compare candidate actives by certified TP load before spraying. Registrants can screen candidates at design stage. The Excluded tier helps too, by removing suspects from monitoring budgets on stated grounds.

## Potential Applications & Impact
- Pre-registration screening of pesticides, biocides, pharmaceuticals and industrial chemicals.
- Catchment-specific monitoring design.
- Prioritising reference-standard synthesis.
- Targeting activated-carbon or membrane investment to wells with the highest certified inventory.
- Treatment-plant variants, such as ozonation or chlorination rule sets with their own ledgers, to flag certified by-product formation.

Meta-level, the approach reframes computational fate prediction from "most likely pathway" to "what can be guaranteed under stated ignorance". It imports the certifying-algorithm discipline from computer science into chemical regulation. The public assumption ledger becomes a shared, improvable object. Each new incubation study tightens intervals and can upgrade or void certificates automatically. This creates a cumulative, institution-independent record that outlives any single agency programme.

## Market/Adoption Feasibility (If Applicable)
Marginal cost is near zero: the software is open source and commodity-hardware operation is expected. The method consumes existing predictors rather than competing with them, so enviPath-style platforms could expose it as a post-processing layer. Adoption drivers are the EU's persistent-mobile hazard classes, drinking-water metabolite limits and growing TP liability for utilities. Barriers are access to parcel-level usage data, trust in rule sets and laboratory capacity for confirmation. The certificate format lowers the trust barrier, because a regulator needs only the small verifier and the ledger, not the full pipeline. Hosting a public registry of catchment cards is an estimated low five-figure annual cost.

## Risk & Counterarguments
- **Vacuous bounds.** With wide intervals, few TPs may certify beyond near-dominators. Mitigation is class-level targets and breaker-edge-guided experiments.
- **Wrong ledger.** A certificate is false if a true rate lies outside its interval or a missed reaction is faster than the slack cap. Certificates must be presented as conditional.
- **Rule gaps.** Missing rules remove true TPs entirely. The unknown sink bounds yield loss but cannot name the missing product.
- **Kinetic assumptions.** First-order branching fails for co-metabolic or threshold-limited kinetics.
- **Misuse.** "Excluded" could be over-read as proof of safety.
- **Known mathematics.** The optimisation resembles known interval-Markov techniques. Inventiveness rests on the applied structure, not new mathematics.

## Open Questions & Future Research Directions
- How tight are the bounds on real registration portfolios, and what slack caps are empirically justified per compartment (aerobic soil, anoxic aquifer, activated sludge)?
- Can moiety-level atom mapping give tighter class certificates than species-level targets?
- Can leaching be included as an interval transport edge in place of the Koc gate, yielding certified groundwater flux?
- Can breaker-edge analysis be turned into a formal value-of-information schedule for public testing budgets?
- Extensions include joint certificates for mixtures sharing a toxicophore and Bayesian ledgers with credible intervals.
- Another extension is coupling to learned reaction predictors whose calibrated uncertainty supplies the intervals.

## Novelty Threshold Justification
**Medium Novelty**, as a cross-domain synthesis. The closest prior art found falls into three groups: probability-ranked pathway prediction ([enviPath](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11304562/), [Tam et al.](https://link.springer.com/article/10.1186/s13321-021-00543-x)), set-based interval analysis of [biochemical networks](https://www.researchgate.net/publication/268237684_Robustness_Analysis_Prediction_and_Estimation_for_Uncertain_Biochemical_Networks), and interval Markov chain reachability (recalled, not searched). Three searches found no work computing worst-case formation yields on rule-generated environmental transformation graphs, and no dominator or cut analysis of such graphs. The new elements are:

- the exact greedy yield bound with stoichiometry,
- explicit open-world and bound-residue slack,
- sound anytime truncation,
- cross-parent aggregation,
- witness certificates with breaker-edge experiment ranking.

The search was limited, so unpublished or differently worded work may exist.

## References & Prior Art Checks
Found by search:
- [enviPath 2024 update](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11304562/)
- [Tam et al. 2021](https://link.springer.com/article/10.1186/s13321-021-00543-x)
- [Frontiers 2021 TP modelling review](https://www.frontiersin.org/journals/environmental-science/articles/10.3389/fenvs.2021.717738/full)
- [FOCUS kinetics guidance](https://www.academia.edu/107340714/Guidance_Document_on_Estimating_Persistence_and_Degradation_Kinetics_from_Environmental_Fate_Studies_on_Pesticides_in_EU_Registration)
- [Uncertain biochemical networks](https://www.researchgate.net/publication/268237684_Robustness_Analysis_Prediction_and_Estimation_for_Uncertain_Biochemical_Networks)
- [ETH thesis](https://www.research-collection.ethz.ch/server/api/core/bitstreams/067e773f-02e2-479e-a59e-4fb0a759a961/content)
- [Kiefer et al. 2019](https://www.eawag.ch/fileadmin/user_upload/tx_userprofiles/upload/kieferka/Kiefer_et_al_2019_NewRelevantPesticideTPsGroundwater_AcceptedManuscript_02.pdf)
- [Arp & Hale 2022](https://doi.org/10.1021/acsenvironau.2c00024)
- [Pharmaceutical biotransformation in activated sludge](https://pubs.rsc.org/em/article/25/8/1322/807907/Combining-predictive-and-analytical-methods-to)

From recall:
- Jonsson & Larsen (1991), interval Markov chains
- Givan, Leach & Dean (2000), bounded-parameter Markov decision processes
- Lengauer & Tarjan (1979), dominators
- Latino et al. (2017), Eawag-Soil
- Regulation (EU) 2023/707

**Prior art searched:**
1. "worst-case bounds formation fraction transformation products interval rate constants first-order reaction network pesticide metabolite uncertainty". Used: FOCUS guidance, Frontiers review, uncertain biochemical networks, ETH thesis.
2. "dominator OR "min-cut" OR "obligate intermediate" graph analysis predicted biotransformation pathway network enviPath persistent transformation products". Used: Tam et al., enviPath 2024, activated-sludge paper.
3. "in silico prioritization persistent mobile pesticide transformation products groundwater pathway prediction half-life mobility workflow suspect list". Used: Kiefer et al., Arp & Hale.

---

### About the Reports
Each innovation on Unpatentable.org is published as a three-part open documentation set:
- **Innovation Report** – the master blueprint describing the first principals concept, mechanism, and rationale behind the invention.
- **Implementation Guide** – a step-by-step, practical manual detailing how to build or prototype the innovation. Includes estimated cost breakdown.
- **Industry Impact Report** – an analytical overview exploring the potential economic, industrial, and societal effects of the innovation.

Together, these documents form a complete public disclosure package — enabling researchers, developers, and policymakers to understand, replicate, and build upon each invention.

---

### Explore this Innovation
- [Innovation Report](https://unpatentable.org/innovation/certified-worst-case-yield-bounds-on-reaction-rule-graphs-for-persistent-metabolite-watchlists)
- [Implementation Guide](https://unpatentable.org/innovation/implementation-guide-certified-worst-case-yield-bounds-on-reaction-rule-graphs-for-persistent-metabolite-watchlists)
- [Industry Impact Report](https://unpatentable.org/innovation/industry-impact-report-certified-worst-case-yield-bounds-on-reaction-rule-graphs-for-persistent-metabolite-watchlists)

### Download PDFs
- [Innovation Report (PDF)](https://unpatentable.org/wp-content/uploads/2026/12/Certified-Worst-Case-Yield-Bounds-on-Reaction-Rule-Graphs-for-Persistent-Metabolite-Watchlists.pdf)
- [Implementation Guide (PDF)](https://unpatentable.org/wp-content/uploads/2026/12/Implementation-Guide-Certified-Worst-Case-Yield-Bounds-on-Reaction-Rule-Graphs-for-Persiste.pdf)
- [Industry Impact Report (PDF)](https://unpatentable.org/wp-content/uploads/2026/12/Industry-Impact-Report-Certified-Worst-Case-Yield-Bounds-on-Reaction-Rule-Graphs-for-Persis.pdf)

---

**Timestamps:**
- [View Main Innovation Report on Arweave](https://arweave.net/QJ1hoTWD-fIb5EieUi_5eSE6IcHmta4vOlnpqgIa520)
- [View Implementation Guide on Arweave](https://arweave.net/JencuSJopSZqK5u8xzuRoBHpyMCz2jxr0tu8-8uFCLA)

**Suggested Citation:**
> Unpatentable.org (2026). *Certified Worst-Case Yield Bounds on Reaction-Rule Graphs for Persistent Metabolite Watchlists.* Defensive Publication Series.
> https://unpatentable.org/innovation/certified-worst-case-yield-bounds-on-reaction-rule-graphs-for-persistent-metabolite-watchlists

---

```json
{
  "domain": "Physical Sciences & Materials",
  "subdomain": "Computational Chemistry",
  "published": "2026-12-02",
  "arweave_main_tx": "QJ1hoTWD-fIb5EieUi_5eSE6IcHmta4vOlnpqgIa520",
  "license": "CC BY 4.0",
  "arweave_implementation_tx": "JencuSJopSZqK5u8xzuRoBHpyMCz2jxr0tu8-8uFCLA",
  "value_unlocked": "$38B"
}
```

Unpatentable.org is a public library of timestamped defensive publications —
open innovations released into the commons to prevent monopolization, democratize knowledge, and accelerate human progress.

License: CC BY 4.0
