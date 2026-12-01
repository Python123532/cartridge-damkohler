# Logbook: Cartridge Damköhler

**Start Date:** Nov 17

## Aim

Basically, I want to know if the shape of the cartridge that releases bacteria into a small hydroponic jar changes where the bacteria end up.

- **Design A** pushes water up through the beads with an air lift.
- **Design B** is a basket sitting next to an air stone.

**My hypothesis:** if the jar mixes way faster than the bacteria can grow or stick to roots, the cartridge shape shouldn't matter.

**Quick terms**

- **Mixing time:** how long until the jar is evenly mixed.
- **Damköhler number (Da):** mixing speed vs. biology speed. Small means mixing wins.
- **Pre-registration:** writing my predictions and pass/fail rules down before I have data, so I can't bend them later.
- **Tier 1:** my first round of bench tests.

## Entries

### Nov 17–19: Literature search

So, three days of reading. Claude helped me find and screen papers, and explained the parts I didn't get. I kept Deckwer 1974, Baird & Rice 1975 and Joshi & Sharma 1979 (how bubbles mix water), plus Rittmann 1982, Peyton & Characklis 1993 and Balla 2025 (whether flow changes how fast beads release bacteria).

**Takeaway:** the mixing formulas exist, but they were built on bigger columns than my jar. And the papers don't agree on flow and bead release.

### Fri Nov 20: Model and plan

I pushed the 2-D model, dye analysis, tests and write-ups I'd built on my computer (`f39b7b6`, `d16b4eb`), then wrote `Continuation.md` with my next steps (`f0d22bd`, `1654c80`, `238d33a`).

**Mentor email 1:** feedback on what to include and leave out, and on my research plan.

**Where I was:** the model says the jar mixes in 6.7–302 s and Da is at most 0.084. So mixing is at least 12x faster than the fastest biology step. Nothing measured yet, though.

### Sat Nov 21: More reading

More literature reading, and I spent some time with the repo and model figuring out what else to do with them. I was busy for a good chunk of the day, so honestly not much got done. No coding.

### Sun Nov 22: Units mistake

Claude caught a mistake in one of my mixing formulas (Deckwer's). It uses centimeter units, and I'd used the metric constant (0.678) instead of the centimeter one (2.7). I fixed it and added notes that my jar is smaller than what those formulas were built on, so they're rough estimates. I also redid Figure 1 and updated the README, results and derivation (`c81bd67`, `b0c84b6`, `da7a452`, `54b8f37`, `8bcbac5`, `3d60695`, `8841066`).

**Result:** my two mixing formulas now agree within 4%. Before, they were about 4x apart. The conclusion held, but I trust the formulas a bit less now.

### Mon Nov 23: Addendum 1

**Mentor email 2:** checked that my conclusions matched my results and that I wasn't overclaiming.

I wrote Addendum 1 (`dc1ab65`). It records the units fix. If I measure a mixing time under 6.7 s, that counts as a miss, not a sneaky win. Anything over 600 s counts against my idea.

### Nov 24–25: Statistics

I researched statistical methods with Claude and talked through them. Three options:

- ASME V&V 20 (model error vs. a combined uncertainty)
- TOST equivalence testing (are A and B the same within a set margin)
- A plain comparison of means (t-test)

### Thu Nov 26: Mentor check

**Mentor email 3:** I told my mentor my ideas and they validated them: the pre-registered pass/fail criteria, the stats approach, and the Tier 1 tests overall. I edited local files, but nothing got pushed.

### Nov 27–28: Coding the tools

I coded the bead stability tool, the cartridge velocity tool and the particle tracking tool (for circulation speed). I'd also been coding for a few days before that. I just didn't push anything until Nov 30.

### Sun Nov 29: Writing check and third opinion

**Mentor email** on the usual 3-day cycle.

I reread all seven write-ups for technical errors in my wording. Wording only, no numbers changed (`ae06393`).

**Claude's third opinion**, after my own checks, the literature and the mentor talks: it helped me see what other input variables to include and how to set up extra tiers of validation.

### Mon Nov 30: Tier 1 locked in

I wrote Addendum 2 (`5f4d662`), which sets the Tier 1 rules before any data exists:

- how I compare model to data with V&V 20
- how the dye and probe methods should agree
- what mixing pattern each design should show
- when a run gets thrown out
- at least 5 repeats per design per method

Then I pushed the Tier 1 protocols, analysis scripts, data templates and the Arduino probe code (`4bd3731`), including an inputs template for measured values. I also added the `Mentorship` and `AI_Disclosure.md` files (`66c3662`, `476574f`).

## Decisions

| Decision | Options | Chosen | Why |
|---|---|---|---|
| Cartridge design | A or B | Test both | I'm not predicting which is faster |
| Model shape for A | flat 2-D or round (axisymmetric) | Run both | They predict opposite results at the top of the jar, so data can tell them apart |
| Mixing formula | Deckwer or Baird & Rice | Use both | They agree within 4% after the Nov 22 fix |
| Circulation speed formula | Joshi & Sharma | Use it, flagged unchecked | Couldn't get the full paper |
| Water flow in the model | made up (prescribed) or fully solved (3-D CFD) | Prescribed for now | 3-D solving is on my next-steps list |
| Measuring mixing | dye video or conductivity probe | Both | They must agree within 2x |
| Model vs. data test | V&V 20, TOST, comparison of means | V&V 20 is the main test | It's the one in Addendum 2 |
| Model grid check | 3 grid sizes plus a convergence check | Use it | Results barely change between grids (0.2–2.3%) |
| Bead release in flow | live bacteria or a stand-in (microspheres) | Stand-in optional; live bacteria go to a later biology project | Needs live bacteria and approvals |

## Where things stand

The model says the jar mixes far faster than the biology happens, so cartridge shape probably doesn't matter at this size. Nothing measured yet.

## TBD

TBD
