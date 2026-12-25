# Review of the website, 24 December 2026: structure and content, judged by simplicity

Written by Claude Fable 5.2 for the Author, and for the AI that will work from it (Opus 5.6).
Companion files of the same day: `REVIEW_2026-12-24_code.md` and `REVIEW_2026-12-24_science.md`. Yesterday's `REVIEW_2026-12-23.md` (IDs WEB-n and VER-n) stays valid; §9 says what became of each.

## 0. To Opus 5.6: read this first

1. **Nothing in this file is approved. Do not change the website, its data files, its build script or the guide without asking the Author first.** Ask per ID (W-1, W-2, …). An ID the Author has not accepted by name is rejected. Silence is a rejection.
2. The review was made read-only; the only file it created is this one. Nothing was built and nothing was deployed. Deploying is the Author's, always.
3. The texts proposed here (§2) are proposals for the Author's own voice. Do not put them on the site as they stand; show them to the Author, who decides the words.
4. Re-check before acting. The site was read at commit **5ac8bcc of the website repository (23 December 2026, "Release 0.14.0")**, in a scratch clone; places are `file:line` in that commit. The Author's own clone was older (18 December) and was not touched. The live site was not fetched, so nothing here is a statement about what is served.
5. Marks: **[checked]** I read the place; **[reported]** a reader agent read it and I did not. Counts made by a reader are the reader's.
6. The site's own rule stands and this review is built on it: "One source for every piece of information" (the site's `README.md`). Most findings below are places where that rule is not yet kept.
7. The judge is the Author's: **simplicity, with enough detail to be scientifically valid.** Where the two pull apart, validity wins, and the detail goes one click down, not away.

## 1. The verdict in short

The first sentence of the home page is good and should be kept: it says in plain words what Roemer is. After it, the site says the same things many times, in several vocabularies, with numbers that do not agree with each other, and under headings that claim more than the paragraphs beneath them admit. The paragraphs themselves are honest, often unusually so: failures are stated in bold on the home page. **The weakness is not what the site hides but that its honesty is in the small print and its claims are in the headings.** A scientist who reads only headings meets "A verified numerical-relativity code"; one who reads the paragraph meets "two of the eight checks pass, six miss at least one mark". Both are on the same screen (index.html:78, :82) [checked].

Three things would make the site simple and valid at once:
1. One statement of what Roemer is and does, used everywhere (§2).
2. Every number and every status generated from one place, shown with what it counts (§3).
3. Fewer pages: one subject, one page, with the detail below it (§4).

In figures [reported]: the eight top pages hold about 8,900 words in their main text; the scalability section 16,100 words on 12 pages; the research section 17,100 words, of which one concluded project has 13,500; the home page 1,638 words, of which 843 are news.

## 2. What Roemer is and does: a proposal

### W-1. One sentence, one paragraph, one name

**The sentence** (for the title, the lead, the meta description, the footer, the citation):

> Roemer is open-source software that solves Einstein's equations for black holes, neutron stars and gravitational waves on one ordinary computer: on its processor, or on an NVIDIA or AMD graphics card with the same numbers, bit for bit.

**The paragraph** (what it does, under the sentence):

> You describe a simulation in a small text file. Roemer evolves the spacetime and the matter in it and writes one file that holds the results, the version of the code and the run file, so that anyone can repeat the run. It follows black holes through orbit, merger and ringdown, and neutron stars with nuclear matter, magnetic fields and neutrinos, and it reads off the gravitational waves. Each part is compared with published results against pass marks, and every comparison is shown, passed or failed: today *N* pass and *M* fail. Roemer is young: its first release was on 11 December 2026.

*N* and *M* come from the data file, never typed by hand (W-8).

Why these words:
- They are the present lead (index.html:38 [checked]) with three changes. "On hardware anyone can buy" becomes "on one ordinary computer", which is what a reader pictures and also tells the truth that one run uses one card today. "Checked for computational equivalence" becomes "the same numbers, bit for bit", which needs no definition. And the paragraph states the two facts a scientist looks for first and now finds only further down or on other pages: how far it is verified, and how old it is.
- One name. Today the software is "Roemer" on the home page, "numerical-relativity" in the meta descriptions of software.html, features.html and comparison.html and in the citation, and "This software" on comparison.html:59 [reported]. Say "Roemer" everywhere, and once, where the reader installs it, "its Rust crates are named `numerical-relativity`".

### W-2. The heading "A verified numerical-relativity code" [checked]
index.html:78. Beneath it: "two of the eight checks pass, six miss at least one mark" (:82) and "Three of its comparisons with papers fail, and the magnetised merger too" (:84). The heading is the largest text on that screen and is not true as a bare statement. Proposal: "What it does today", with the tally of W-8 as its first line. The paragraphs can stay as they are.

### W-3. One wording for the property of the graphics card, and its scope [checked + reported]
The property has five wordings: "computationally equivalent", "checked for computational equivalence", "identical to the last bit" (software.html:58), "verified to the last bit" (software.html:7), "bit-level verification" (comparison.html:37); the coined term appears 21 times on the top pages, and the build replaces the changelog's "bit for bit" by it (build/build.py:78–82). A term that must be explained is not simpler than the three plain words it replaces. Proposal: "the same numbers, bit for bit" in every lead; if the Author keeps the term, define it once, on the page that documents the property, and link to that definition.

The scope, for validity. "Every GPU result" (index.html:38, software.html:58) stands against the site's own statements that one experimental boundary for cosmology runs on the processor only (features.html:69) and that "Two errors on the GPU are repaired that gave wrong results without a message" (index.html:109). The code review of the same day adds three facts a careful reader could find: the older tests of the right-hand side on the card assert agreement to 10⁻¹³, not equality (C-42); four diagnostics on the processor are summed in an order that depends on thread scheduling (C-12); after a failed step the blocks of several cards hold other values than one card. None of this breaks the property; all of it means the sentence should say what is tested: **"in every test that compares them, the card's numbers equal the processor's bit for bit; *n* such tests, on *m* card models"**, with a link to the record. The lead's claim has no link to its evidence today [reported].

### W-4. "Verified" has two meanings [reported]
On about.html:53 and software.html:7 it means that the card equals the processor; on verification.html:37 it means agreement with papers. A physicist reads the second meaning into every use. Proposal: "equal on card and processor" for the first; "compared with published results" for the second; never "verified" as a bare adjective for the code.

### W-5. The facts a scientist needs on the home page
Seven lines, each with its link, in place of the six cards of prose (index.html:82–87):

1. **Equations:** Einstein's equations in the forms Z4c, CCZ4, Z4cc, BSSN and generalized harmonic.
2. **Numerical method:** finite differences of fourth order, Runge-Kutta 4 in time, nested boxes that follow the objects (the order of accuracy is today only on features.html:61 [reported]).
3. **Matter:** a relativistic fluid with nuclear tables, magnetic fields, neutrinos; fields of your own through a small interface.
4. **Hardware:** a processor or one NVIDIA or AMD card; *m* card models tested; one run over several cards is planned, not released (today a reader learns this only on comparison.html:67 [reported]).
5. **Compared with papers:** *N* pass, *M* fail; what passed (the short binary of two black holes against the catalogue), what failed (the list, one line each).
6. **Known faults of this release:** the three lines of software.html:108, once.
7. **Who and how:** one author with an AI assistant, which wrote most of the commits (the site's own data file records 1,805 of 1,923 [checked, data/facts.json]); licence; how to cite. Today on the home page only in the footer [reported].

A scientist decides in one minute whether to trust a code from exactly these seven lines. They are all true today and all already on the site, scattered.

### W-6. The home page in order
Lead (W-1) → the seven facts (W-5) → the three films, each with its verdict in the caption → install in two lines → news as **one line per release** with a link. Today the news is 843 of the page's 1,638 words; the entry of 23 December is one paragraph of about 330 words (index.html:109 [checked]). The caption of the first film says nothing about the result, while the page it links to says "Judged on 23 December 2026: failed" (verification/neutron-star-merger/index.html:37 [reported]): a picture of a failed check at the top of the home page needs its verdict in the caption. The quotation (74 words) and the hero's five buttons stand before any fact; the quotation is the Author's to keep, and it would lose nothing below the facts or on About.

## 3. Numbers and statuses that do not agree

### W-7. One count of tests, each with what it counts
In one data file, data/facts.json [checked]: `tests_total` 878; the sum of its four parts (63 + 589 + 137 + 32) is 821; `stats.total.tests` is 814; the core has 589 in one place and 598 in the other, the card crate 137 and 140. On the pages: "814 test cases" (software.html:82), "878 tests" (verification.html:133) [reported]; and for the card, in one paragraph, "the GPU suite 127 of 127" and "all 156 GPU tests passed" (index.html:109 [checked]), with 140 on software.html:88. Each figure is probably right for what it counts; no page says what that is. Proposal: one generated sentence, for example "*a* tests in the workspace; of these *b* run on a card (*c* on NVIDIA, *d* on AMD, because …)". Yesterday's WEB-2; still open.

### W-8. One tally, and what it counts [checked + reported]
The overview shows "65 checks: 47 passed (72 %), 16 failed (25 %), 2 not tested" and "16 areas: 8 passed, 6 partially passed, 1 failed, 1 not tested" (verification.html:79 [checked]); About says "29 comparisons with papers" (about.html:58 [checked]). The three counts agree with the data file. They count different things, and no page says how they relate.

**The 72 % is the headline, and it mixes three kinds of evidence.** By a reader's count in data/verification.json: of the 47 passes, 11 are comparisons with published papers, 20 are tests against exact solutions or against the code's own finer grid, and 16 are tests that the software equals itself (card against processor, a resumed run against a straight one). **Against papers: 29 comparisons, 11 passed, 14 failed, 2 superseded, 2 not judged.** A scientist's question is "how does it compare with the literature", and the answer is 11 of 29, not 72 %.

Proposal: three counts kept apart, in this order, computed by the build and identical on the home page, About and Verification: *compared with published results*; *tested against exact solutions and convergence*; *software equal to itself*. "Partially passed" for an area needs its definition beside it, or the area shows its counts instead. The home page says of the testbeds "two of the eight checks pass" where features.html:61 says "all 'Apples with Apples' tests" with no result [reported]; with a generated tally the second cannot happen.

### W-9. "Marks fixed before the run" [reported]
verification.html:37 states it as the rule. The news on the home page says eight comparisons "had been judged without a pass mark fixed beforehand" and that one measure was "chosen after that first comparison had been seen" (index.html:109, :111). Both are true at different dates. Proposal, one sentence: "Since 23 December 2026 every mark is committed before its run. Checks judged earlier with the result known are labelled so in the table."

### W-10. Performance: every number with hardware, size, version and date where it stands [reported]
- No measured run carries a version: data/measurements.json has date and source only, while 19 releases appeared between 11 and 23 December. The row of the RTX 4090 says "Tested with 0.14.0"; its speed was measured on 11 December (scalability/gpus.html:95).
- "About 50 times faster" (scalability.html:62, :66) compares a desktop's card (0.58 s) with "a laptop's processor", unnamed (28.8 s). The repository's record has 24.0 s on 16 threads of the same computer as the card: about 41 times. A ratio across two computers is not a property of the software. Give the ratio on one computer, name the processor.
- Two tables of whole-run times on scalability/multi-gpu.html (:393–402, :415–423; 19 times such as "3.4 h", "23 h") are **calculated** and read as results; "All times are calculated" follows both in small print (:456). Every table of calculated numbers needs "Calculated, not measured" in its heading, as the page already does once (:351).
- Every H100 row rests on "c = 3.3 ns, assumed" (:368); the model takes the H100 as 4.3 times faster than the RTX 4090, while the site's own table of measured cards gives 13.3 ns against 4.6 ns, 2.9 times (scalability/gpus.html:95, :121). The sentence "One H100 is quicker than two or even four RTX 4090s" (:428) depends on the assumed figure.
- "Nothing is estimated" (scalability/measurements.html:55) stands above "about 15 min" (:64).
- "The full suite of 0.14.0" is 127 tests on one card and 156 on the other, without the reason (scalability/gpus.html:84–85).
- "about 40 times faster than eight processor threads" (releases.html:82) has no hardware and no link.

### W-11. What is not released reads as available [reported]
The first screens of the scalability pages say "planned" correctly. Further down, the method is in the present tense ("A faster GPU gets a larger share", scalability/multi-gpu.html:193; "A computation can use the level that fits it", scalability.html:57; the title "From one processor to many graphics cards", scalability.html:36), and only section 11 of 12 says "Several GPUs have so far only been emulated in tests. Nothing has been measured on two real cards." (:507). Proposal: that sentence at the top of every page about several cards, kept up to date from the record (the repository's newest coordination commit speaks of two real computers tested; the page should say exactly what was measured and no more).

## 4. Structure: one subject, one page

### W-12. The menu: eight items, three strips of tabs [checked + reported]
Menu (partials/header.html [checked]): Home, Software, Docs, Verification, Scalability and performance, Research, Roadmap, About. Below it: 6 tabs under Software, 13 under Verification, 5 under Scalability; five buttons in the hero; "Where to go next" repeats five menu items (index.html:122–126). Proposal, six items:

| Menu | Holds | Replaces |
|---|---|---|
| **Roemer** (home) | W-6 | index |
| **Get started** | install, first run, what it can and cannot do (one generated table), licence and citing | software, features, get-started, licence |
| **Guide** | the chapters | docs |
| **Verification** | one generated table, then one page per area | verification and its 13 tabs |
| **Performance** | W-13 | scalability and its 5 tabs |
| **Research** | W-15 | research |

About and Versions (W-14) are reached from the footer and from the home page's last line. Yesterday's WEB-4; still open.

### W-13. Performance: two pages in place of twelve [reported]
- **Performance** (measured): the first screen says in four lines what a run costs on what hardware (three reference runs, each with card, points, time, version, date); that a grid larger than the card's memory costs 2.7 times the time; and that several cards are planned. Below: the 33 cards in one table; the 135 measured runs in one table generated from data/measurements.json, not seven pages.
- **Several cards (planned)**: what is designed, what is measured (W-11), every calculated table labelled.
- The method of dividing a run over cards (scalability/multi-gpu.html:56–378) is documentation and belongs in the guide.
- "Weak scaling", "strong scaling" and "efficiency" do not occur on a section named Scalability, and no scaling curve is measured. Until one is, the honest name of the section is "Performance". The matrix of 5 levels × 14 computations × 4 statuses (scalability.html) has a status "In progress" that its legend lacks (:78, :87–90), and uses "level" for a level of scaling and for a refinement level (:62).
Yesterday's WEB-5; still open.

### W-14. Versions: one page from Roadmap and Releases [reported]
Release 0.14 is told five times (index.html:109; releases.html:61–62, :67; roadmap.html:120, :168); 0.10 to 0.13 four times each; the paragraph on 0.15 stands verbatim on two pages (roadmap.html:51, releases.html:57); both pages have the headings "Coming next" and "Released". Of the roadmap's 4,658 words the four future rows take 698. Proposal: one page: released (one line per release, linked to the changelog), next, then, 1.0; "plans, not promises, without dates"; the history moves to About.

What a visitor who plans to use the software should be told and is not: decision D65 says that run-file format 4 comes in 0.16 with no support for older run files, that 1.0 reads checkpoints of 0.16 and later, and that the generalized harmonic and scalar Gauss-Bonnet runs are experimental at 1.0. None of it is on roadmap.html, releases.html or docs/run-files.html. Other disagreements with the register: D70's order (failed checks first, except neutron stars over several cards) against the roadmap's "First, before new features … Then …" (:52); the repairs of 0.15 are three on the page and more in the register (D64, D68, D73, D74, D76, D78, D80), some of them breaking; "Earlier if it is ready" (roadmap.html:51) refers to a date the page no longer has (D79); internal item codes "(items 4a, 4b, 4c, 3y-6, 7e, 7c, 6x-g)" (:53) mean nothing to a visitor. Yesterday's WEB-3; still open.

### W-15. Research: answer first, one template, and a line between research and verified software [reported]
- Two templates: one page with fixed headings (three projects) and five tabs.
- A standard first line on every research page: "Research in progress, outside the verified software." Today the rule is stated once, on research.html:43.
- research.html names a further planned study. The Author should check that the public page says only what is meant to be public.
- The page of the moving-excision study (20 December) lacks the newer stages and says that shells force short time steps, which the study's plan later found untrue; it is stale against the repository.
Yesterday's WEB-7; still open.

### W-16. Each fact in one place [reported]
- The result of 0.14 ("three pass, four fail"): index.html:109; software.html:104, :107; releases.html:61, :67. The four status paragraphs of software.html:107–110 repeat releases.html:61–64 word for word.
- The limitations of 0.14: index.html:109; software.html:108; releases.html:62; features.html:62, :64, :67, :69; comparison.html:65.
- "all 156 GPU tests passed, 0 values differ": six places.
- The install commands: index.html:97–99; software.html:72, :77; get-started.html:65, :95; features.html:70.
- Lists of what it does: five pages.
Proposal: the limitations live in the guide's chapter (docs/validation.html#known-limitations) and every other page links there in one line; the install lives on Get started; the release's result lives on Versions. The build can enforce it: a fact that the generator writes in more than two places is a sign.

### W-17. The comparison with other codes [reported]
comparison.html names Einstein Toolkit, SpECTRE and GRChombo; it is dated and modest in tone. It is not sourced: no link, version or paper per code; Roemer's column has sentences where theirs has "Yes"; cells such as "Partly, in newer modules" cannot be checked; and the codes that run on graphics cards are left out (from memory, to verify: AthenaK, GRaM-X, Dendro-GR). A maintainer of any of the three would object, with reason. Either source every cell (link and date per cell, the GPU codes included), or replace the page by two sentences on Get started: what Roemer is for (one computer, one card, the same numbers bit for bit) and that it "does not replace any of them, and implements less physics than the frameworks", which is the sentence of the project's own paper draft. The second is simpler and cannot be wrong.

### W-18. Small faults [reported unless marked]
- "Known limitations of release 0.13" and "of release 0.12" both link to `#known-limitations-of-release-011` (index.html:110, :111).
- releases.html:57 links to `CHANGELOG.md#unreleased`; the changelog of the released code begins at 0.14.0.
- data/roadmap.json says "far more than there are GPUs" where scalability/multi-gpu.html:196 says "Blocks are as large as possible"; the first is shown on no page.
- `build/__pycache__/build.cpython-314.pyc` is committed [checked in the file list]. Yesterday's WEB-9.
- Words a physicist from another field does not know and meets without explanation on the top pages: "computational equivalence", "Z4c", "punctures", "Apples with Apples", "worldtube", "RAM expansion", "crates", "golden runs", "pass marks". One line of glossary each, or plain words.

## 5. The verification pages [reported unless marked]

The section is the site's strongest part in substance: every one of the 16 failed rows is in the overview, on its area page and among the open problems; each states its cause as shown, likely or not known; marks carry commit and date; changes of criterion are on record; the counts are generated from one file with assertions in the build. **Nothing is hidden. What softens the picture is the 72 % (W-8) and the word "validated" (W-20).**

### W-19. Say what "passed" means, and how each pass was judged
"Passes" for one check is defined in one place (verification/spacetime-benchmarks.html:68: "only if every one of its marks is met"); the memory passes by another rule (verification/waves.html:178: "One worldtube that passes every mark carries the claim"). By a reader's reading of the data file, of the 11 passes against papers: **one** was a first judgement by a mark committed before the run; five were judged again on 23 December with earlier results known; two passed after a failure; two after a changed criterion or measure; one has no commit. No summary says this, and decision D81 (a replacement check needs a new run after its mark is committed) is not on the site. Proposal: one definition at the top of the overview, and a column "how judged" with four values: mark first; mark after earlier results; after a failed first judgement; criterion changed. This is the honest form of W-9, and it is the single addition that would most raise a referee's trust in the table.

### W-20. "Validated" beside a failed or re-judged check
Yesterday's two cases (VER-1, VER-2) are repaired: the fluids chapter now says "compared with" and "Not every comparison passes … Three comparisons fail", and the Proca chapter says the mark "is missed by one charge". Still standing:
- docs/boson-stars.html:49: "What is validated is the equilibrium of the stars" [checked]; that check is Failed (verification/fundamental-fields.html:74).
- docs/library.html:113–114: "Parts marked experimental run but are not yet validated against their published references." Only two parts are marked; `hydro` has four failed comparisons and `waveforms` one, and features.html:64 says "Magnetic fields are not validated against a published merger". By implication everything unmarked is validated.
- verification.html:68: "Each area of physics is verified against the paper(s) named in the table below"; one area is Failed, six partial, three have no paper.
- docs/null-infinity.html:206: "Validated against the catalogue waveform SXS:BBH_ExtCCE:0001", without the changed measure that verification/waves.html:144 records; likewise the cosmology chapter's "Validated against Ning et al. 2026 … after a change of criterion".
- "The memory is validated at one worldtube only" (verification/open-problems.html:91, docs/validation.html:176, features.html:67); at the other it misses a mark.
- scalability/measurements.html:55: "One line per problem Roemer was verified against", failed ones included.
Proposal: one verb, "compared with", and one verdict, "passed" or "failed", with W-19's qualifier; "validated" and "verified" only where a generated status line puts them.

### W-21. The release test's table says "Passed" for values that are known to be wrong
The prose is right (verification/release-test.html:107: "Seven of the 37 quantities are the comparisons with papers themselves … The others pin our own recorded values, so that any change shows."). The table is not: all 37 rows carry the pill "Passed" under "Verdict" (verification/releases/0.14.0.html:73), among them "Radiated energy" and "Radiated angular momentum" (:80–81), which are "Failed" against their paper (verification/waves.html:106). Proposal: pinned rows read "Unchanged"; a pinned value that is known wrong says so. The pinned mass 0.96008 (:77) looks unlike the judged 0.95128 (verification/black-holes.html:113); by the reader's arithmetic it is another run and not divided by the total mass; the record should say which. Yesterday's VER-3 and VER-9.

### W-22. What a row lacks to be checked by an outsider
All 29 comparisons with papers have paper, quantity, mark and commit, and the build enforces it. Missing:
- **The version, commit, date and hardware of the run behind each number.** "Since" is the version that first had the check, not the run's.
- **An error estimate of the code's own number.** Today: "no error bar", "no order of convergence is known", "show no trend".
- **The run file and the command** per row.
- **The evidence in the released tree.** For ten re-judged rows the page cites `verification/ten-checks` at a commit that is in neither the release tag nor `main` (verification.html:66). A reader who follows the reference from the released code finds nothing.
- The 38 rows without a paper give no date for their mark and name no test.
- One list of what was never tested.

### W-23. Disagreements inside the section
- New failures in 0.14: "four comparisons with papers … now fail" (index.html:109, software.html:107, releases.html:61, roadmap.html:120) against eighteen re-judged checks, eleven failed (verification.html:66). The other seven are only on the verification pages.
- The collapsing Gowdy run with Z4c: "2.2 / 2.4 / 2.4 times the paper's" (verification/spacetime-benchmarks.html:83), "2.0 to 2.6 times" (docs/benchmarks.html:102), "up to 2.6 times" (the changelog).
- verification/cosmology.html:68 says "4 checks: 4 passed, 0 failed" [checked] above a row that reads "FAILED" under the pill "Superseded criterion"; the rule that superseded rows are not counted is only on the overview (:114).
- "Martí & Müller" without a year; "the published mode calculations" without a paper, with a mark ("order 1 to 2") that does not fit its result ("within 1%") (verification/neutron-stars.html:73, :75).
- "The peak amplitude agrees to 0.5 %" (verification/black-holes.html:126) without the radius, while waves read at one radius are 4 to 7 % too large (verification/waves.html:124–125).

### W-24. The section's structure
34 pages, about 30 tables; the overview has 388 words before its first table; each area page prints its comparisons with papers twice (build/build.py:594–613); the merger's numbers stand in five places; the faults stand in Open problems and in the guide (docs/validation.html:143). Smallest structure that loses nothing:
1. **Overview:** the definition of "passed", the three counts of W-8, and one table with a row per comparison with a paper: quantity; paper with year and arXiv or DOI, table or figure; mark, its commit, how judged (W-19); result with resolutions and error; verdict; cause if failed; version, commit, date, hardware; run file; data.
2. **Area pages:** one table each, then the diagnoses. A reproduction page holds the long record, or goes.
3. Checkpoints merge into the page on equality of card and processor.
4. Open problems keeps only what is not a failed row, in one text shared with the guide.
5. Release records stay; pinned rows read "Unchanged".

The page on equality of card and processor (verification/computational-equivalence.html:65 [checked]) is more exact than every lead that cites the property: "In the tests every GPU path has given the processor's values with zero differing values", and it admits that some older tests accept small differences. W-3 should take its wording from there and link to it; the page itself should link the release record that holds the counts (127 tests, 22 golden runs and 6 run files on one card, 156 tests on the other), which it does not.

## 6. The guide [reported]

About 69,000 words in 30 chapters (fluids 12,088; run files 8,832; the tests chapter 4,254). Install, check and run commands agree between guide, home page and Get started.

### W-25. The first page and the way to a first result
- The first heading is "The numerical-relativity user guide" (docs/index.html:36); "Roemer" comes only in the body, beside a flat list of 30 chapters.
- Nine chapters stand between the first run and the first physics chapter; two unfinished formulations precede neutron stars.
- **The known limitations, the text a scientist needs most, fill most of chapter 29, "Running the tests"** (validation.md:133–237), under anchors named `known-limitations-of-release-011` and `-010` for today's limits. They deserve their own early chapter and a stable anchor.
- The shortest way to a plot of a black hole passes through five chapters, and none holds it whole. The first run is a neutron star without a plot; it prints its results with `cargo run --release -p numerical-relativity --example h5dump`, which needs a clone of the repository that `cargo install` does not give (not tested by the reader).
Proposal, the reader's first page, 99 words, for the Author to reword:

> Roemer solves Einstein's equations on a computer: black holes, neutron stars and the gravitational waves they send out. You describe a simulation in a short text file, run one command, and get one HDF5 file. It runs on a processor or a graphics card, with identical results.
>
> 1. Install: `cargo install roemer`.
> 2. First run: a neutron star in a few minutes, with a plot.
> 3. Then a black hole.
>
> Before you use a result, read Methods (what is solved, and how) and Known limitations (what is wrong or untested). The evidence, failures included, is on the Verification pages.

And the chapters in seven groups: Start; Method and limits; Physics; Experimental; Running; Reference; Developers.

### W-26. One methods chapter, with references
For scientific validity this is the guide's largest gap: there is no page a referee could cite for what is solved and how. The facts sit in six chapters, and several have no reference:
- Z4c itself: variables and damping only (conventions.md:14–24, design.md:31–32); no defining paper, no evolution equations. The other formulations are referenced.
- Space and time: "4th-order centred differences", "upwinded advection", "6th-order Kreiss-Oliger dissipation", "classical RK4, or the low-storage 5-stage 4th-order scheme of Carpenter and Kennedy" (design.md:35–41), without references. With a fluid, spacetime and fluid take a third-order Runge-Kutta step; only the fluids chapter says so.
- Mesh refinement: Berger-Oliger, "4th-order Lagrange in space, quadratic in time" (black-holes.md:144–149); the consequence, third-order convergence across boxes, is stated elsewhere.
- **The outer boundary: one line** (design.md:42), although three of the known faults are laid to it.
- The tetrad of Ψ₄: only "the same tetrad".
- Units and conventions: G = c = M☉ = 1 appears only in passing; the signature and the sign of the extrinsic curvature are not stated. conventions.md:55 says "Cell-centred" of a grid that has a point at the origin, while the fluids chapter puts the spacetime "on the points".
- Not in the guide at all, and a reader would want it there: that the default Ricci term is not the published one and that the algebraic constraints are not imposed by default (both are decisions of the register; the science review of the same day discusses them).

### W-27. Reference chapters open with the old format
Both reference chapters begin with the frozen research format: run-files.md:14–90 (format 3 begins at :92) and outputs.md:7–53 (its CSV files). The HDF5 layout that every new user gets is at run-files.md:620–626. Old formats belong in an appendix, and with format 4 (decision D65) they go.

### W-28. Experimental parts say so at the top, or not
Clear at the top: the hyperboloidal chapter, magnetic fields, boson stars. Not clear at the top: generalized harmonic (verdicts at :133), scalar Gauss-Bonnet, cosmology's FLRW exterior, and the fluids chapter, whose three failed comparisons are at line 427. Proposal: one generated status line under each chapter's title, from the verification data: what is compared with which paper, passed or failed.

### W-29. Words and small faults
- Refinement levels "count from 1 (the coarsest)" (run-files.md:576) and are "level 0" elsewhere (:358; fluids.md:722). A user will set the wrong level.
- `pip install roemer` (python.md:15, the home page) against `pip install numerical-relativity` (features.html:70).
- Undefined at first use: "Z4c", "TOV", "RAM expansion", "the R1 binary", "con2prim".
- fluids.md:427 names Baiotti et al. 2005, which occurs nowhere in the verification data.
- The guide's limitations and the verification pages disagree in the two places of W-20; one generated source ends that.

Not read by the guide's reader beyond headings and openings: 16 of the 30 chapters (library, matter, extensions, gpu, cluster, generalized harmonic, scalar Gauss-Bonnet, initial data, neutrinos, magnetic fields, lorene, fuka, boson stars, Proca stars, cosmology, null infinity). The "missing" items of W-26 rest on word searches. Not read by the verification reader: release records before 0.14, the reproduction folders beyond searches; no paper was opened, so published numbers are unchecked.

## 7. Proposed order, if the Author accepts any of it

1. **Truth first, an hour or so of work each:** W-2 (the heading), W-3 (scope of the card's property), W-9 and W-19 (how each pass was judged), W-20 ("validated"), W-21 ("Unchanged"), W-10 (labels on calculated tables, the baseline), W-11, W-15's first three points, W-18, W-23, W-29.
2. **One source:** W-7 and W-8 in the build, so that counts cannot disagree again; W-22's columns as the data arrives; W-28's status lines.
3. **The message:** W-1, W-4, W-5, W-6, W-25's first page, after the Author has settled the words.
4. **What a referee would look for:** W-26 (the methods chapter) and W-22 (version, error, run file per row).
5. **Fewer pages:** W-12 to W-14, W-16, W-17, W-24, W-27, with redirects from every old address (the site already keeps redirect stubs).

Steps 1 and 2 change no structure and remove every place where a careful reader could catch the site contradicting itself. Step 4 is what turns a candid site into a citable one.

### The whole proposal on one screen

| Today | Proposed |
|---|---|
| "A verified numerical-relativity code" | "What it does today", with: compared with published results, 11 of 29 pass |
| "every GPU result … computationally equivalent" in five wordings | "in every test that compares them, the same numbers, bit for bit", linked to its record |
| 72 % passed | three counts: against papers; against exact solutions; software equal to itself |
| 8 menu items, 24 tabs | 6 menu items |
| Scalability: 12 pages, 16,100 words, calculated tables that read as measured | Performance: one page of measurements with version and hardware; one page "Several cards (planned)" |
| Roadmap and Releases tell each release four or five times | Versions: one line per release |
| Research in two templates; the concluded study's pages read as live claims | one template, the answer first, a line that separates research from the verified software |
| The guide's limitations in chapter 29; no methods page | "Known limitations" and "Methods" as chapters 4 and 5 |

## 8. What is good and should be kept
- The first sentence of the home page.
- Failures in bold on the home page's cards, and "Before you use it for science" (software.html:108), once.
- "not recorded" where no record exists; "Calculated, not measured"; "Refused, not wrong" (scalability/gpus.html:62); the labels of the 33 cards.
- Rules fixed beforehand and negative results stated plainly on the research pages; "What this does not show".
- The complete first run on get-started.html:69–85.
- The site's rule of one source, and the generator that already writes the verification table from data.

## 9. Yesterday's IDs

| Yesterday | State at 5ac8bcc |
|---|---|
| WEB-1 one generated verification table | generated now (build/build.py:1200); three tallies remain: W-8 |
| WEB-2 one test count | open: W-7 |
| WEB-3 a release entered once | open: W-14, W-16 |
| WEB-4 six menu items | open, eight: W-12 |
| WEB-5 scalability on one page | open, twelve pages: W-13 |
| WEB-7 one template for research pages | open, two: W-15 |
| WEB-8 one vocabulary | open, five wordings of one property: W-3, W-4 |
| WEB-9 no tracked generated output | open: W-18 |
| WEB-10 update the clone | the Author's clone was still at 18 December; this review used a fresh one |
| VER-1, VER-2 "validated against" in the guide | both repaired; what still stands is W-20 |
| VER-3, VER-9 the release test pins values, some known wrong | the prose now says so, the table does not: W-21 |

## 10. What was not read
The live site; `data/news.json`; `privacy.html`, `terms.html`; link targets were not followed; numbers were not checked against their records except where stated. Reader agents read the top pages, the scalability, research, roadmap and release pages, the verification pages and the guide under a limit of about twelve tool calls each; what each left unread is at the end of §6 and in the list above.
