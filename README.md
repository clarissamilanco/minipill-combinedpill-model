# Why Is the Minipill So Strict?

**Modeling hormone levels in progestin-only and combined birth control pills**

02-120 Programming for Scientists · Fall 2026 · Final Project

> **Status:** In progress. First version of the app live November 20, 2026.
>
> **Live app:** [clarissamilanco.github.io/minipill-combinedpill-model](https://clarissamilanco.github.io/minipill-combinedpill-model/) · **Video demo:** _link coming_

> This is an educational model built for a course project. It is not medical advice. If you have questions about your own birth control, talk to a doctor or pharmacist.

---

## In plain terms

- **Each pill is a burst of hormone that the body then clears.** Levels peak an hour or two after the pill and fall until the next one.
- **The minipill's hormone clears fast.** Half of it is gone in about 8 hours, so by the next day very little is left. A pill 3 hours late lets levels fall about 23% below their usual daily low. A skipped pill lets them fall about 88% below.
- **The combined pill's progestin clears slowly.** Half of it is gone in about a day and a half, so each pill stacks on what's left of the last one and levels build up over the pack.
- **The combined pill's estrogen makes that build-up bigger.** It makes the liver produce more SHBG, a protein that holds onto the progestin and slows its removal, so levels build up about twice as high by week 3 (see [SHBG and the combined pill](#shbg-and-the-combined-pill)).
- **So a late combined pill matters much less.** A pill 3 hours late dips its levels about 4% below their usual low (the minipill: 23%). A whole pill missed dips them about 28% (the minipill: 88%).
- **Each pill's CDC limit lands at a similar dip.** The minipill 3 hours late dips 23%; the combined pill with one pill missed, still under CDC's 48-hour limit, dips 28%. Past 48 hours (two pills missed) it dips 49%.

Try it in the [live app](https://clarissamilanco.github.io/minipill-combinedpill-model/); [How to use](#how-to-use) walks through each chart.

## The question

The progestin-only "minipill" has to be taken within a 3-hour window: CDC guidance counts a minipill taken more than 3 hours late as missed [1]. A single combined pill, on the other hand, can be up to 48 hours late without needing backup contraception; only at 48 hours or more (two or more pills missed) does the CDC advise condoms or abstinence until 7 days of pills have been taken in a row [2].

> **[1]** CDC. *Recommended Actions After Late or Missed Progestin-Only Pills* (CS39620-D). U.S. Selected Practice Recommendations for Contraceptive Use, 2024. [`sources/cdc_missedpill_guidance.pdf`](sources/cdc_missedpill_guidance.pdf) ([copy hosted by UCSF Beyond the Pill](https://beyondthepill.ucsf.edu/wp-content/uploads/2025/01/recommended-action-late-missed-progestin-508.pdf))
>
> **[2]** CDC. *Recommended Actions After Late or Missed Combined Oral Contraceptives* (CS39620-C). U.S. Selected Practice Recommendations for Contraceptive Use, 2024. [doi:10.15620/cdc/251909](https://doi.org/10.15620/cdc/251909) · [`sources/cdc_missedpill_combined.pdf`](sources/cdc_missedpill_combined.pdf)

**Why the difference?** This project tests how much of it comes down to how fast each hormone leaves the body (its half-life), and how much comes from the two hormones in the combined pill affecting each other.

My starting hypothesis:

- **Norethindrone**, the hormone in the minipill, has a half-life of about 8 hours, so very little is left by the time the next pill is due.
- **Levonorgestrel**, the progestin in the combined pill, lasts about 30 to 36 hours.
- The **estrogen** in the combined pill (ethinyl estradiol) makes the liver produce more SHBG, a blood protein that binds levonorgestrel and slows its clearance. So levonorgestrel builds up over the month in a way norethindrone never does.

## What the program does

The app simulates hormone levels in the blood for both pills side by side: the minipill (0.35 mg norethindrone, every day) and a combined pill (Alesse: 0.10 mg levonorgestrel + ethinyl estradiol, 21 active / 7 placebo). You can:

- enter a weight and height and see how body size changes the levels;
- take the day-15 pill on time, up to 23.5 hours late, or miss one or two pills;
- watch how far hormone levels fall and how long they take to recover.

There is no single "safe" hormone level, because the minipill only stops ovulation in about half of users and works largely by thickening cervical mucus. So instead of using a made-up threshold, the app compares each pill against itself: **how far below that pill's usual daily low point do levels fall when a dose is 3 hours late versus 48 hours late?** If the drops are similar, half-life explains the timing rules. If not, something else must matter too.

## How to use

Open the [live app](https://clarissamilanco.github.io/minipill-combinedpill-model/). It runs in any browser, on a phone or a computer; there's nothing to install. Blue is always the minipill, orange the combined pill. Hover over (or tap) any chart to read exact values. The bar at the top jumps to each section and shows the BMI the charts are using; click the BMI to change it.

1. **The headline.** The two cards at the top give the main result at normal BMI: how far each pill's hormone falls below its usual daily low when a pill is 3 hours late or missed.
2. **When a pill is late.** Drag the slider to make the day-15 pill 0–23.5 hours late, or use the buttons: *On time*, *3 h late*, *12 h late*, *1 pill missed*, *2 pills missed*. Each pill is shown as a percent of its own usual daily low (the dotted 100% line), so both fit one scale. Under the chart, **Lowest level** is how far each pill falls and **Extra time below usual low** is how long it stays under.
3. **Body size.** Enter a weight and height (switch between kg, cm and lb, ft in at the left). The panel shows the BMI, how fast the model clears the hormones compared with normal BMI, and each hormone's half-life. Every chart tagged with a BMI redraws to match. The default (60 kg, 166 cm, BMI 21.8) uses the drug labels' values unchanged.
4. **How it works.** Three sections show where the numbers come from:
    - **One pill each:** both hormones after a single pill, with the label's measured values as dots (mean ± SD). Switch between **Log** and **Linear** scales, and tick **One-compartment versions** off to hide the simpler models that miss the label peaks.
    - **SHBG:** how the combined pill's estrogen raises SHBG over a pack, against the values measured in the Alesse study.
    - **A month of pills:** 28 days of each pill. The shaded band is the combined pill's placebo week; open circles are Alesse measurements; the faint dashed line is the combined pill without the SHBG effect.
    - **The equations:** every equation the model uses, step by step (absorption, blood and tissues, the one-pill formula, SHBG, body size, the late-pill measure), with a table of each drug's parameter values.

**Things to try**

- Compare each pill at its CDC limit: the minipill at **3 h late** vs. the combined pill at **1 pill missed**. The dips are similar (23% vs. 28%).
- Then try **2 pills missed**, past the combined pill's 48-hour limit.
- Raise the weight to a BMI above 30 and watch both dips shrink. Read the caveat in the Body size section first: this is the model's result, not what the obesity study was worried about (see [Body size (BMI)](#body-size-bmi)).

Single-drug pages, from earlier in the project: [norethindrone](https://clarissamilanco.github.io/minipill-combinedpill-model/app/norethindrone_preview.html) and [levonorgestrel without SHBG](https://clarissamilanco.github.io/minipill-combinedpill-model/app/levonorgestrel_preview.html).

## How the model works

Each hormone uses a compartment model with oral absorption. A pill puts a dose into the gut, the hormone moves from the gut into the blood, and the body clears it from the blood:

$$\frac{dG}{dt} = -k_a G$$

$$\frac{dC}{dt} = \frac{F \, k_a \, G}{V} - k \, C, \qquad k = \frac{\ln 2}{t_{1/2}}$$

| Symbol | Meaning |
| --- | --- |
| G | amount of hormone still in the gut |
| C | concentration of hormone in the blood |
| kₐ | absorption rate (chosen to match each drug's time to peak) |
| F | fraction of the dose that reaches the blood (bioavailability) |
| V | volume of distribution |
| k | elimination rate, set by the half-life |

Each pill taken adds one dose to G at the time it's taken.

**Second compartment (norethindrone).** The one-compartment model can't match norethindrone's measured levels (see checks below), so norethindrone gets a second, "tissue" compartment that exchanges drug with the blood:

$$\frac{dA_1}{dt} = F \, k_a \, G - (k_{10} + k_{12}) A_1 + k_{21} A_2, \qquad \frac{dA_2}{dt} = k_{12} A_1 - k_{21} A_2, \qquad C = \frac{A_1}{V_1}$$

After a dose, levels first fall quickly as drug moves into the tissues (half-life ≈ 0.8 h), then slowly as it is eliminated (half-life ≈ 7.8 h). The five rates and volume are **fitted** to the label's single-dose values (time to peak, peak, average and 24-hour levels, half-life) by `scripts/fit_norethindrone.py`, not measured. The fit can't separate absorption from the fast tissue phase, so those two rates individually aren't well determined; the curve itself is.

**Levonorgestrel (no SHBG yet).** Levonorgestrel uses the same two-compartment model, fitted by `scripts/fit_levonorgestrel.py` to **day 1** of the Alesse study: a single dose, before the estrogen has raised SHBG. The four day-1 values (peak, time to peak, AUC, half-life) can't fix all five rates, so the absorption rate is **assumed** (0.8 /h). Any value from 0.4 to 1.2 /h fits exactly and gives nearly the same 24-hour level and late-pill drop (`--profile` prints the table).

### SHBG and the combined pill

**What SHBG is.** Sex hormone–binding globulin is a protein made by the liver that carries sex hormones in the blood. Levonorgestrel binds it strongly: about half of the levonorgestrel in blood is on SHBG (42–68%, Levette label).

**How the combined pill raises it.** The pill's estrogen, ethinyl estradiol, doesn't bind SHBG itself but makes the liver produce more of it. In the Alesse study, SHBG rose from 57 to 81 to 93 nmol/L on days 1, 6 and 21.

**What that does to levonorgestrel.** Over the same days, levonorgestrel's clearance fell almost by half (CL/F 53.7 → 40.8 → 28.4 mL/h/kg), so exposure on day 21 was about twice day 1's. The minipill has no estrogen, so its SHBG stays put and norethindrone never builds up this way. This is the "two hormones affecting each other" half of the project's question.

```
estrogen → liver makes more SHBG → more levonorgestrel held in blood → cleared more slowly → levels build up
```

**How the model does it.** SHBG is a sixth state. While active pills are taken (estrogen counts as "on" for 24 h after each pill), it moves toward a plateau, and in the placebo week (or after missed pills) it drifts back to baseline:

$$\frac{dS}{dt} = k_S\,(S_{\text{target}} - S), \qquad k_{10}(t) = k_{10}\left(\frac{S_0}{S}\right)^{\gamma}$$

`scripts/fit_shbg.py` fits the SHBG curve exactly through the three measured values (S₀ = 57, plateau 93.5 nmol/L, half-way in 3.2 days), then fits the strength γ = 1.33 to the measured AUC on days 6 and 21. The levonorgestrel parameters from day 1 stay fixed.

**Limits.** The label also shows *unbound* levonorgestrel rising and its unbound clearance falling (2.79 → 1.57 L/h/kg), so the estrogen effect isn't binding alone. In the model, SHBG stands for the whole effect. The label's volume of distribution also shrinks over the cycle (Vz/F 2.66 → 1.43 L/kg), which the model doesn't include, so it underpredicts the week-3 peak.

### Body size (BMI)

**The data.** Edelman et al. (2009) gave Alesse to 10 women of normal BMI (mean 21.9) and 10 with obesity (mean 37.3). Levonorgestrel's half-life was 25.6 h vs. 52.1 h; volume of distribution and SHBG didn't differ. Same volume with twice the half-life means clearance × 0.49.

**In the model.** `clearance_factor_for_bmi` in `params.py` scales `k10` (clearance) by 1 up to BMI 21.9, by 0.49 from 37.3 up, and smoothly in between (log of clearance linear in BMI). Nothing else changes. The comparison page takes weight and height (kg/cm or lb/ft-in), works out BMI and redraws every chart.

**Assumptions.** Only two groups were measured, so the in-between curve is a guess; it stays flat above 37.3 because the heaviest women in the study (BMI ≥ 40) looked like the rest of the obese group. The label studies are taken to be normal-BMI women. **Norethindrone has no BMI data**: the minipill gets the same change as an untested assumption.

**Check.** Clearance matches by construction. Levonorgestrel's half-life rises ×1.75 in the model (34 → 60 h) vs. ×2.03 measured, because the two-compartment model can't change both with `k10` alone.

**Result.** Slower clearance keeps levels higher, so in the model a higher BMI makes a late pill dip *less*:

| BMI | Minipill, 3 h late | Combined, 3 h late | Minipill, 1 missed | Combined, 1 missed |
| --- | --- | --- | --- | --- |
| 21.9 | 23% | 4% | 88% | 28% |
| 30 | 20% | 3% | 83% | 21% |
| 37.3 | 16% | 2% | 76% | 16% |

This doesn't capture Edelman's concern, which is about the start of each pack: obese women took about twice as long to reach steady levels, and had a lower first-day peak (1.9 vs. 2.5 ng/mL, not statistically significant). Slower clearance alone can't produce a lower peak, so whatever caused it isn't in the model.

## How I know it's right

| Check | What it tests | Expected result | Status |
| --- | --- | --- | --- |
| Exact single-dose solution | The numerical simulation | Matches the Bateman function (one compartment) and the exact matrix solution (two compartments) | ✅ Passing |
| Mass balance | No drug appears or disappears | Absorbed + eliminated + remaining = total dose | ✅ Passing |
| Steady-state accumulation | Repeated daily dosing | 1 / (1 − e^(−kτ)): ≈ 1.14 for norethindrone, ≈ 2.35 for levonorgestrel (30 h half-life) | ✅ Passing |
| Norethindrone single dose | Published label values | Peak ≈ 4,800 pg/mL near 1.2 h; ≈ 130 pg/mL at 24 h | ❌ One compartment (7.6-fold drop vs. 37-fold) · ✅ Two compartments (all label values within 5%) |
| Levonorgestrel single dose | Alesse day 1 (0.10 mg, before SHBG rises) | Peak 2.75 ng/mL at 1.6 h; AUC 35.2 ng·h/mL; half-life 34.3 h | ❌ One compartment (peak 0.69, 4-fold too low) · ✅ Two compartments (all four within 2%) |
| SHBG effect | A behavior the science requires | Without SHBG, the model underpredicts levonorgestrel's ~2-fold rise in AUC from day 1 to day 21; with it, the gap closes | ✅ Without SHBG: day-21 AUC 35 vs. 68 · ✅ With SHBG: 67 vs. 68 ng·h/mL (fitted) |
| SHBG over the pack | Alesse SHBG on days 1, 6, 21 | 57, 81, 93 nmol/L; back toward baseline in the placebo week | ✅ Exact (fitted) |
| Combined pill steady state | Alesse values **not used in the fit** | Low before the next pill ≈ 1.9 ng/mL; peak ≈ 6.0 ng/mL | ✅ Low 2.04 ng/mL (+7%) · ⚠️ Peak 4.94 ng/mL, within SD but low (volume kept fixed) |
| Late pill, both pills | The project's question | Same delay hurts the minipill more | ✅ 3 h late: 23% vs. 4% below the usual low |

As expected, the one-compartment model **fails** the norethindrone 24-hour check: the measured drop is about 37-fold in 24 hours, much steeper than the 7.6-fold an 8-hour half-life predicts. A second compartment fixes it: the steep early drop is drug moving into the tissues, not leaving the body.

| Norethindrone, single 0.35 mg dose | Label | One compartment | Two compartments |
| --- | --- | --- | --- |
| Time to peak | 1.2 ± 0.5 h | 1.2 h | 1.18 h |
| Peak | 4,817 ± 1,533 pg/mL | 851 pg/mL | 4,724 pg/mL |
| Average over 24 h | 885 ± 250 pg/mL | — | 914 pg/mL |
| Level at 24 h | 130 ± 47 pg/mL | 113 pg/mL | 129 pg/mL |
| Half-life | 7.7 ± 0.5 h | 7.7 h (input) | 7.8 h |

The fitted model implies a clearance of about 230 L/day and a volume of about 1 L/kg, lower than the label's "about 600 L/day" and "about 4 L/kg". Those label figures come from separate studies and don't match the label's own concentration data, so I fit to the concentrations.

Levonorgestrel shows the same pattern. With the Alesse label's own clearance and volume, one compartment puts the day-1 peak at 0.69 ng/mL, 4 times lower than measured, so it also gets a second compartment.

| Levonorgestrel, Alesse day 1 (0.10 mg) | Label | One compartment | Two compartments |
| --- | --- | --- | --- |
| Time to peak | 1.6 ± 0.9 h | 1.6 h | 1.6 h |
| Peak | 2.75 ± 0.88 ng/mL | 0.69 ng/mL | 2.75 ng/mL |
| AUC | 35.2 ± 12.8 ng·h/mL | 35.2 (input) | 35.2 ng·h/mL |
| Half-life | 34.3 h (from CL/F and Vz/F) | 34.3 h (input) | 34.3 h |
| Level at 24 h | not reported | 0.44 ng/mL | 0.32 ng/mL |

**What's missing without SHBG.** Taken daily for 21 days, the model without SHBG predicts a day-21 AUC of 35 ng·h/mL and a low point of 0.84 ng/mL just before the next pill. Alesse measured 68 ng·h/mL and 1.9 ng/mL. The day-21 AUC gap (×1.9) matches the label's fall in clearance from day 1 to day 21 (53.7 → 28.4 mL/h/kg, ×1.9), which is the SHBG effect.

**With SHBG.** Fitted to the day-6 and day-21 exposure, the model matches both (48.0 vs. 46.0 and 66.8 vs. 68.3 ng·h/mL) and predicts the week-3 low before the next pill at 2.04 ng/mL, against 1.9 measured.

| Alesse, 0.10 mg daily | SHBG model / label (nmol/L) | AUC over the day, model / label (ng·h/mL) | Peak, model / label (ng/mL) | Low before next pill |
| --- | --- | --- | --- | --- |
| Day 1 | 57 / 57 | – | 2.75 / 2.75 | – |
| Day 6 | 81 / 81 | 48.0 / 46.0 | 4.09 / 4.52 ± 1.79 | – |
| Day 21 | 93 / 93 | 66.8 / 68.3 | 4.94 / 6.0 ± 2.65 | 2.04 / 1.9 ± 1.0 |

**Late pill, both pills.** Pills on time until day 15, then that pill late or missed (later pills on their usual time). The dip is the lowest level, as a percent below that pill's usual daily low:

| Day-15 pill | Minipill (norethindrone) | Combined pill (levonorgestrel + SHBG) |
| --- | --- | --- |
| 3 h late | 23% | 4% |
| 12 h late | 66% | 15% |
| 1 pill missed | 88% | 28% |
| 2 pills missed (48 h) | 99% | 49% |

At each pill's CDC limit the dips are similar: 23% for the minipill at 3 hours, 28% for the combined pill with one pill missed (under 48 hours). This compares hormone levels only.

## Running it

**Online:** Use the live app (link above). Nothing to install; see [How to use](#how-to-use).

**Offline:** open `app/pill_comparison.html` in a browser. The charts work without a server.

**Locally** (Python 3.13+):

```
py -m venv .venv
.venv\Scripts\activate        # macOS/Linux: source .venv/bin/activate
pip install -r requirements.txt
```

**Running the tests:**

```
pytest
```

**Refitting norethindrone** (prints the fitted values to copy into `src/minipill/params.py`):

```
python scripts/fit_norethindrone.py
python scripts/fit_levonorgestrel.py             # add --profile to compare absorption rates
python scripts/fit_shbg.py                       # SHBG curve and strength, from Alesse Table I
python scripts/export_comparison_data.py         # re-embed the model's curves (9 BMIs) in app/pill_comparison.html
```

## Repository layout

```
sources/    Drug labels and papers the parameters come from
src/        The model and simulation code
tests/      Checks against exact solutions and published values
scripts/    Parameter fitting
app/        The web app (norethindrone_preview.html: early interactive charts)
journal/    Claude Code session logs (my build journal)
```

_This layout will be updated as the project grows._

## Key parameters

Full tables, with sources for every value, are in [`sources/`](sources/).

| Hormone | Half-life | Notes |
| --- | --- | --- |
| Norethindrone (minipill) | 7.7 ± 0.5 h | Peak ≈ 1.2 h after a dose; taken daily with no break |
| Levonorgestrel (combined) | ≈ 30 h single dose (Seasonale); 34 h on day 1 and 36 ± 13 h at steady state (Alesse) | Binds SHBG; rises about 2-fold over the cycle with Alesse (Levette label says 3- to 4-fold) |
| SHBG (combined pill) | Half-way to its plateau in ≈ 3.2 days (fitted) | 57 → 93.5 nmol/L with daily estrogen; slows levonorgestrel clearance as (57 / SHBG)^1.33 |
| Ethinyl estradiol (combined) | ≈ 15 h single dose; 18 ± 4.7 h at steady state | Raises SHBG ≈ 1.7-fold; broken down partly by CYP3A4 |

## Assumptions and limitations

- Hormone level is used as a stand-in for protection. In reality, the minipill also works through cervical mucus, and the model doesn't simulate ovulation itself.
- Parameters are averages from label studies. Real people vary. Body size changes only clearance, from one small study of levonorgestrel (see "Body size"); the same change is assumed for norethindrone.
- The SHBG effect is calibrated to one study (Alesse, 22 women), not measured directly. SHBG stands for the whole estrogen effect on levonorgestrel's clearance, and the shrinking volume of distribution isn't modeled, so week-3 peaks are underpredicted.
- Ethinyl estradiol itself isn't simulated: estrogen counts as "on" for 24 h after each active pill.
- Drug interactions, food, and vomiting or diarrhea are not modeled (yet).

## Possible extensions

- **Body size, start of pack:** model the first week after the placebo week, where Edelman et al. saw the obese group's risk, and look for what could lower the first-day peak (absorption, volume).
- **Drug interactions:** a drug like rifampin speeds up the enzyme that breaks down ethinyl estradiol, which should lower SHBG and then levonorgestrel.

## Sources

- Teorell, T. (1937). Kinetics of distribution of substances administered to the body. *Archives Internationales de Pharmacodynamie et de Thérapie*, 57.
- [Norethindrone 0.35 mg prescribing information](https://medlibrary.org/lib/rx/meds/norethindrone/)
- [Levonorgestrel/ethinyl estradiol prescribing information (Alesse)](https://www.drugs.com/pro/alesse.html)
- [Levonorgestrel/ethinyl estradiol prescribing information (Seasonale)](https://www.drugs.com/pro/seasonale.html)
- [Levonorgestrel/ethinyl estradiol package insert (Levette)](https://www.sahpra.org.za/wp-content/uploads/2020/08/Levette_PI_Actor-Pharma_MCC-FormatJuly-2015.pdf)
- Centers for Disease Control and Prevention. (2024). [Recommended actions after late or missed progestin-only pills](https://beyondthepill.ucsf.edu/wp-content/uploads/2025/01/recommended-action-late-missed-progestin-508.pdf) (CS39620-D). *U.S. Selected Practice Recommendations for Contraceptive Use.* (Copy hosted by UCSF Beyond the Pill.) The "<48 h / ≥48 h" columns apply to drospirenone pills only.
- Centers for Disease Control and Prevention. (2024). [Recommended actions after late or missed combined oral contraceptives](https://doi.org/10.15620/cdc/251909) (CS39620-C). *U.S. Selected Practice Recommendations for Contraceptive Use.* https://www.cdc.gov/contraception/hcp/usspr/
- Edelman, A. B., et al. (2009). [Impact of obesity on oral contraceptive pharmacokinetics and hypothalamic-pituitary-ovarian activity](https://pmc.ncbi.nlm.nih.gov/articles/PMC2736633). *Contraception*, 80(2), 119–127.

## About

Built by _[your name]_ for 02-120 Programming for Scientists at Carnegie Mellon University, Fall 2026, with Claude Code as a collaborator.
