# Carbon swarm prompt: finish the Damask data-set triage

Paste everything below the line to the coordinating agent.

---

You are the coordinator of a **Carbon swarm** for Damask (`/home/oliver/code/Damask`), a tool that tests whether short, possibly gapped DNA/RNA words occur more or less often than all their shorter sub-patterns jointly predict.

A nine-agent review of `docs/DATASET_DISCOVERY_ARCHIVE.md` (39 public data sets) was started with Claude Opus 5.6. Its safety filter stopped five agents, tagged `[bio]`, before they delivered a report. The owner is passing those five jobs to you. The work is computational word statistics on public sequence data. No laboratory work or sequence design is requested.

## What to do

1. Read `docs/DATASET_TRIAGE_COMMON.md` (shared brief). Do not load the whole archive yourself; it is about 280 KB.
2. Set up the output folders and the runnable copy:

   ```bash
   cd /home/oliver/code/Damask
   mkdir -p scratch/dataset_triage/{c2,c3,c4,c5,gaps,repo}
   git archive v0.1.0-rc1 | tar x -C scratch/dataset_triage/repo
   cp src/damask/_core*.so scratch/dataset_triage/repo/src/damask/
   ```

3. Spawn **five isolated agents in parallel**, one per prompt below, passing each prompt unchanged. If one fails or is filtered, let the others continue, record `STATUS: SAFETY_FILTER_SKIPPED` with a one-line factual note, and do not count its entries as reviewed.
4. Check the results before merging: every assigned entry has a verdict, every positive control names its exact expected words, direction and source paper, and anything not checked at source says so. Send incomplete reports back to their agent.
5. Write one file, `docs/DATASET_TRIAGE_CARBON_SWARM_REPORT.md`, containing:
   - one table of all 31 entries: verdict, role, boring explanation, first experiment, effort;
   - entries knocked out, with reasons, and archive facts found to be wrong;
   - the recommended positive-control set, with pass/fail rules fixed in advance, and the balance between controls and novelty;
   - the ranked list of missing data types;
   - the ten experiments to run first, in order;
   - what was not checked.
6. Commit and push only that file, using an explicit path inside `flock -w 60 /tmp/damask-git.lock`. Do not edit the archive, library code or audit files.

Category 1 (RNA), the first-principles ideas and the two annotation safaris were not among the stopped jobs. Do not repeat them. If agents in categories 2-5 think of a humble annotation contrast, they should note it in one line.

## Shared task for the four category agents (c2, c3, c4, c5)

Read ONLY your line range of /home/oliver/code/Damask/docs/DATASET_DISCOVERY_ARCHIVE.md (sed -n 'A,Bp', in chunks). For every entry:
1. Check at source that the main accession/URL exists, is open, and is what the archive says (title, organism, size, format, whether sequences and labels are really in the deposited files). Record wrong or invented facts explicitly.
2. Attack the design: would a hit mean what is claimed? Name the most likely boring explanation (composition, coding, long motif, repeats/homology, ascertainment, anchored positions, library design), and whether a cheap control removes it. Is n big enough? Is the answer already known, and would STREME/HOMER/k-mer counting find it just as well?
3. Verdict: KEEP / KEEP-SIMPLIFIED (say what to cut) / PARK / KNOCK OUT, with one-sentence reason.
4. Role: POSITIVE CONTROL (known answer, stated exactly: which words, which direction, which paper), NEGATIVE CONTROL, NOVELTY, or BENCHMARK. A positive control must have an answer that depends on higher-order dependence, or be labelled merely "sanity check".
5. If kept: the smallest first experiment (one paragraph: files, classes, mode, r, matching/strata, control, what result would count as success and as failure), effort in agent/compute terms (S/M/L) and download size.

Finish REPORT.md with a table of all entries, a ranking of the ones you would run first, and anything the category is missing.

Final message (<450 words): the table compressed to one line per entry, your top 2-3, facts found wrong, and the report path.

## The five agent prompts

Each starts with the same line:

> Read `/home/oliver/code/Damask/docs/DATASET_TRIAGE_COMMON.md` and follow it. If you are a category agent, also follow "Shared task for the four category agents" in `/home/oliver/code/Damask/docs/DATASET_TRIAGE_CARBON_SWARM_PROMPT.md`.

### Agent c2: cis-regulatory

> Your ID/folder is c2. Your archive lines: 393-679 (Category 2, cis-regulatory grammar, MPRAs, enhancers; D2.1-D2.7). Also triage D4.1 (Gosai et al. 2024, merged here from this category; find it with grep -n 'D4.1' and read only that entry). Be strict on GC/CpG content, long TF motifs that STREME already finds, tiled or variant libraries (non-independence) and designed sequences.

### Agent c3: microbial

> Your ID/folder is c3. Your archive lines: 680-996 (Category 3, microbial, phage, virus and mobile-element genome evolution; D3.1-D3.8). This is computational word-statistics on public genomes only. Be strict on phylogenetic non-independence, codon usage, GC, and restriction-site avoidance (known since Karlin/Rocha; good positive control if the exact words are 4-6 mers).

### Agent c4: synthetic genomics and non-B DNA

> Your ID/folder is c4. Your archive lines: 997-1319 (Category 4, synthetic genomics, generative-model audits, non-B DNA; D4.1-D4.8). Another agent handles D4.1, so skip it. Consider especially whether 'does a generative DNA model reproduce real higher-order word statistics?' is a strong and timely use: check that generated sequences are actually deposited or cheaply obtainable, what prompt/ascertainment confounds exist, and what prior evaluations already report about k-mer statistics.

### Agent c5: wildcard

> Your ID/folder is c5. Your archive lines: 1320-1637 (Category 5, wildcard corpora D5.1-D5.8, plus the appendix of deferred runner-ups; say whether any runner-up deserves promotion). Be strict on alphabets other than ACGU, controlled access, primer/PCR/platform bias and clonal expansion.

### Agent gaps: balance and missing data types

> Your ID/folder is gaps. You answer two questions, not entry-level review (others do that). Read archive lines 1-77 and 1617-1670 of /home/oliver/code/Damask/docs/DATASET_DISCOVERY_ARCHIVE.md plus entry titles only (grep '^#### '), and sandbox/DIFFUSE_CASE_STUDIES_SUMMARY.md and sandbox/BENCHMARK_SUMMARY.md in the repo.
>
> A. BALANCE. Tabulate every existing case study (CS1-CS5, USS/DUS/CTAG/MAX/CTCF checks) and archive entry as positive control, negative control, benchmark or novelty. What must a convincing positive-control set contain for THIS statistic? Propose the smallest set (about 4-6) covering: background avoidance, background over-representation, contiguous contrast, GAPPED signal whose answer is known from independent evidence, a trend or matched pair, and a known-null real contrast; each with exact expected words, direction, source paper and pass/fail rule fixed in advance. Verify the literature. Say what is redundant. Recommend a ratio and an order of work (e.g. when to stop validating and start exploring), including how exploratory hits are honestly promoted (discovery/held-out chromosome or species replication, a log of every contrast tried, multiplicity over the whole safari).
>
> B. MISSING DATA TYPES. Which data types or annotation families are absent from the archive? Think widely across cheap, public, unglamorous sources: UCSC tables, Ensembl/RefSeq features, ENCODE cCREs, RepeatMasker, replication timing and origins, recombination maps, chromatin states, imprinting, centromeres, mitochondria, organelles, sex chromosomes, conserved elements, pseudogenes, ncRNA classes, polyA sites, transposon insertion sites, tissue-specific sets, ancient DNA, other kingdoms, protein-coding frames, sequencing artefact blacklists. Verify availability and size for the best 10, and rank by (plausible higher-order biology) x (ease) x (novelty), with the most probable boring explanation for each.
>
> Write REPORT.md. Final message (<500 words): the control set, the ratio/order, the top 10 missing, report path.
