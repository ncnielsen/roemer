# Review of the website, 24 December 2026: structure and content, judged by simplicity

Written by Claude Fable 5.2 for the Author, and for the AI that will work from it (Opus 5.6).
Companion files of the same day: `REVIEW_2026-12-24_code.md` and `REVIEW_2026-12-24_science.md`. Yesterday's `REVIEW_2026-12-23.md` (IDs WEB-n and VER-n) stays valid; §9 says what became of each.

## 0. To Opus 5.6: read this first

1. **Nothing in this file is approved. Do not change the website, its data files, its build script or the guide without asking the Author first.** Ask per ID (W-1, W-2, …). An ID the Author has not accepted by name is rejected. Silence is a rejection.
2. The review was made read-only; the only file it created is this one. Nothing was built and nothing was deployed. Deploying is the Author's, always.
3. The texts proposed here (§2) are proposals for the Author's own voice. Do not put them on the site as they stand; show them to the Author, who decides the words.
4. Re-check before acting. The site was read at commit **fc7a0a8 of the website repository (23 December 2026, "Release 0.14.0")**, in a scratch clone; places are `file:line` in that commit. The Author's own clone was older (18 December) and was not touched. The live site was not fetched, so nothing here is a statement about what is served.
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

### W-8. One tally of the verification
Three tallies today: "29 comparisons with papers" (about.html:58); 67 items in data/verification.json; "8 passed, 6 partially passed, 1 failed, 1 not tested" (verification.html:79) [reported]. A reader's count in the data: of 29 items with a paper, 14 fail, 11 pass, 2 are superseded, 1 is under way, 1 not tested; the repository's own plan says of 0.14 "65 checks, 47 passed, 16 failed, 2 not tested". The home page says of the same testbeds "two of the eight checks pass" where features.html:61 says "all 'Apples with Apples' tests" with no result. Proposal: the build computes two lines from the data file and writes the same two lines on the home page, About and Verification: comparisons with papers (pass, fail, other), and all checks (pass, fail, other). "Partially passed" needs a definition or should go: a check with a mark passes or fails.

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

## 5. The verification pages

*(To be completed from the reader's report.)*

## 6. The guide

*(To be completed from the reader's report.)*

## 7. Proposed order, if the Author accepts any of it

1. **Truth first, one hour of work each:** W-2 (the heading), W-3 (scope of the card's property), W-9 (marks), W-10 (labels on calculated tables, the baseline), W-11, W-15's first three points, W-18.
2. **One source:** W-7 and W-8 in the build, so that counts cannot disagree again.
3. **The message:** W-1, W-4, W-5, W-6, after the Author has settled the words.
4. **Fewer pages:** W-12 to W-14, W-16, W-17, with redirects from every old address (the site already keeps redirect stubs).

Steps 1 and 2 change no structure and remove every place where a careful reader could catch the site contradicting itself.

## 8. What is good and should be kept
- The first sentence of the home page.
- Failures in bold on the home page's cards, and "Before you use it for science" (software.html:108), once.
- "not recorded" where no record exists; "Calculated, not measured"; "Refused, not wrong" (scalability/gpus.html:62); the labels of the 33 cards.
- Rules fixed beforehand and negative results stated plainly on the research pages; "What this does not show".
- The complete first run on get-started.html:69–85.
- The site's rule of one source, and the generator that already writes the verification table from data.

## 9. Yesterday's IDs

| Yesterday | State at fc7a0a8 |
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
| VER-1, VER-2 "validated against" in the guide | see §6 |

## 10. What was not read
The live site; `data/news.json`; `privacy.html`, `terms.html`; link targets were not followed; numbers were not checked against their records except where stated. Reader agents read the top pages, the scalability, research, roadmap and release pages, the verification pages and the guide under a limit of about twelve tool calls each; what each left unread is in §5 and §6.
