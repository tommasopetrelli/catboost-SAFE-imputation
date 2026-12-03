const fs = require('fs');
const { Document, Packer, Paragraph, TextRun, HeadingLevel, Table, TableRow, TableCell,
  WidthType, ShadingType, AlignmentType, LevelFormat, BorderStyle, Footer, PageNumber } = require('docx');

const FONT = 'Calibri';
const W = 9026; // A4 text width with 1" margins (11906 - 2*1440)
const border = { style: BorderStyle.SINGLE, size: 4, color: 'B7B7B7' };
const borders = { top: border, bottom: border, left: border, right: border };

const r = (t, o = {}) => new TextRun({ text: t, font: FONT, ...o });
const p = (runs, o = {}) => new Paragraph({ children: (typeof runs === 'string' ? [r(runs)] : runs), spacing: { after: 120, line: 276 }, ...o });
const h1 = t => new Paragraph({ heading: HeadingLevel.HEADING_1, children: [r(t)], spacing: { before: 280, after: 140 } });
const h2 = t => new Paragraph({ heading: HeadingLevel.HEADING_2, children: [r(t)], spacing: { before: 220, after: 110 } });
const h3 = t => new Paragraph({ heading: HeadingLevel.HEADING_3, children: [r(t)], spacing: { before: 160, after: 80 } });
const b = (runs, lvl = 0) => new Paragraph({ numbering: { reference: 'bul', level: lvl }, children: (typeof runs === 'string' ? [r(runs)] : runs), spacing: { after: 80, line: 276 } });
const code = t => new Paragraph({ children: [new TextRun({ text: t, font: 'Consolas', size: 18 })], spacing: { after: 0 }, shading: { type: ShadingType.CLEAR, fill: 'F3F3F3' }, indent: { left: 284 } });
const eq = t => new Paragraph({ alignment: AlignmentType.CENTER, children: [r(t, { italics: true })], spacing: { before: 60, after: 120 } });

function table(widths, rows, header = true) {
  return new Table({
    width: { size: W, type: WidthType.DXA }, columnWidths: widths,
    rows: rows.map((row, i) => new TableRow({
      tableHeader: header && i === 0,
      children: row.map((cell, j) => new TableCell({
        borders, width: { size: widths[j], type: WidthType.DXA },
        margins: { top: 60, bottom: 60, left: 100, right: 100 },
        shading: header && i === 0 ? { type: ShadingType.CLEAR, fill: 'DCE6F0' } : undefined,
        children: [new Paragraph({ children: [r(String(cell), { bold: header && i === 0, size: 19 })] })]
      }))
    }))
  });
}
const gap = () => new Paragraph({ children: [], spacing: { after: 60 } });

const children = [
  new Paragraph({ children: [r('CatBoost imputation of SAFE Q8A', { size: 36, bold: true })], spacing: { after: 60 } }),
  new Paragraph({ children: [r('Changes to the pipeline relative to the MSc thesis', { size: 28 })], spacing: { after: 60 } }),
  new Paragraph({ children: [r('Reference: T. Petrelli (2026), “Measuring Financing Gaps with Machine Learning — Survey Evidence from SAFE in the European Union”, Bocconi MSc thesis. Repository: tommasopetrelli/catboost-SAFE-imputation.', { size: 19, color: '555555' })], spacing: { after: 60 } }),
  new Paragraph({ children: [r('Change log version 3 — 3 December 2026', { size: 19, color: '555555' })], border: { bottom: { style: BorderStyle.SINGLE, size: 6, color: '2E5C8A', space: 6 } }, spacing: { after: 200 } }),

  h1('1. Purpose of this document'),
  p('This document records every modification made to the imputation code after the thesis was submitted, and explains for each one what the thesis did, why it was changed, what the code now does, and how the thesis results are affected. It is updated each time the pipeline is modified, so that the paper’s methodology section and any reply to referees can be traced back to specific code changes.'),
  p('Each change has an identifier (C1, C2, …), the script and block it touches, and the thesis section it relates to. The thesis setting can always be reproduced: where a change alters estimates, the original behaviour is kept behind a switch.'),

  h1('2. Summary of changes'),
  table([700, 2700, 1500, 2200, 1926], [
    ['ID', 'Change', 'Thesis ref.', 'Script / block', 'Effect on results'],
    ['C1', 'Class weights: optional, and corrected before evaluation and imputation draws', '§3.2.2, §4.1', 'Model I — Blocks 0, 1, 5, 6, 7, 8, 9', 'Changes imputed values and all holdout metrics'],
    ['C2', 'TVD and mean shift computed on expected shares (mean of predicted probabilities) instead of argmax labels', '§4.2.1, §4.3.1, Table 9, §4.5', 'Model I — Blocks 1, 8, 11', 'Changes Table 9 distributional rows; argmax version still reported'],
    ['C3', 'Correct grouping variables for “by sector” and “by size” diagnostics', 'Table 9', 'Model I — Block 8', 'Relabels / recomputes two rows of Table 9'],
    ['C4', 'Tail-risk diagnostics in expected (probability) form, plus top-bracket share and discrimination (AUC); guardrail of the selection rule redefined accordingly', '§4.3.1, Table 9, §4.5', 'Model I — Blocks 1, 8, 11', 'Adds rows to Table 9; changes the TBU guardrail of the selection rule'],
    ['A1', 'Two models: “full” (all questions) imputes Q8A where it was asked; “common” (only questions comparable after Q8A was discontinued) imputes the post-2022 waves. Question availability table and mapping file', '§3.2.1, §3.3', 'Model I — Blocks 0, 1, 3, 9, 10', 'Changes all post-2022 imputations; in-window imputations change only through B1'],
    ['A2', 'New script Combine_Models.R: merges the two runs into the final dataset (q8a_source) and compares the two models on the holdout waves (seam check)', '—', 'Combine_Models.R; Model I — Blocks 0, 8', 'New output: final dataset and cross-model comparison table'],
    ['B1', 'Time indices (wave_agg, wave, orig_wave) removed from the predictors', '§3.2.1', 'Model I — Blocks 0, 3, 4', 'Changes all imputations and holdout metrics'],
  ]),
  gap(),
  p([r('Status: ', { bold: true }), r('code changes implemented and tested on synthetic data (formulas checked by hand; C4 metrics checked against Monte Carlo draws; A1, A2 and B1 checked end to end on a synthetic panel with CatBoost mocked). The pipeline has not yet been re-run on the SAFE microdata, so the new numbers for Tables 9–11 are pending. Model II is unchanged.')]),

  h1('3. Change C1 — Class weights'),
  h3('What the thesis did'),
  p('Both models weighted each training observation by w_k = median(n_1,…,n_K) / n_k, where n_k is the number of observations in bracket k (thesis §3.2.2, “Class imbalance and weighting”). Rare brackets — above all the top bracket (> EUR 1 million) — therefore received a much larger weight. The stated aim was to reduce over-allocation to the modal bracket.'),
  h3('Why this is a problem'),
  p('Weighting class k by w_k in a multinomial log-loss multiplies the odds of that class by w_k. The model’s predicted probabilities are therefore no longer estimates of P(Y = k | X): they are systematically shifted towards the rare brackets.'),
  p('This matters because the final imputation (Block 9) does not assign the most probable bracket; it draws a bracket at random from the predicted probability vector. With weighted probabilities, rare brackets are drawn too often. Because the top bracket is valued at EUR 1.5 million, this mechanically inflates the euro-valued financing gap. The weights help only when the bracket is assigned by argmax, which is not how the dataset is filled.'),
  p('Illustration on synthetic data with the thesis bracket frequencies (top bracket ≈ 3%): the average predicted probability of the top bracket rises from 3.0% without weights to 18.9% with the thesis weights, and returns exactly to 3.0% after the correction below.'),
  h3('What the code does now'),
  p('A switch CLASS_WEIGHT_MODE in Block 0 selects one of three settings:'),
  b([r('"none" (default): ', { bold: true }), r('no class weights. Predicted probabilities stay calibrated to the observed bracket frequencies, so the random draw reproduces the true bracket shares on average.')]),
  b([r('"corrected": ', { bold: true }), r('class weights as in the thesis during training, followed by a prior-shift correction of every probability vector before it is used for evaluation, hyper-parameter selection or the imputation draw:')]),
  eq('p̃_ik = (p_ik / w_k) / Σ_j (p_ij / w_j)'),
  b([r('"legacy": ', { bold: true }), r('thesis setting (weights, no correction). Used only to reproduce the thesis numbers.')]),
  p('The correction is applied consistently in the grid search (Block 6, so log-loss is computed on corrected probabilities), in the holdout evaluation (Block 8) and in the imputation (Block 9). New helper functions in Block 1: class_weight_map(), row_weights(), correct_probs().'),
  h3('Effect on results'),
  p('Under "none" or "corrected", the imputed brackets, the euro-space metrics (which use the probability-weighted expected midpoint) and the financing-gap aggregates all change. The expected direction is fewer top-bracket imputations and therefore lower euro gaps, especially in the fully imputed waves after 2022. Individual-level metrics computed on argmax labels (accuracy, QWK, macro F1, tail-risk rates) may get worse under "none", because without weights the argmax rarely selects small brackets; this is expected and is not a problem for the estimand (see C2 and C4).'),
  h3('Does this still meet the purpose the thesis gave to the weights?'),
  p('The thesis motivated the weights with two aims (§3.2.2): (i) avoid over-allocating firms to the modal bracket, so that the tails do not disappear from the imputed data; (ii) improve performance in the tails, above all the top bracket, which carries most of the euro value.'),
  b([r('Aim (i) is met without weights. ', { bold: true }), r('Over-allocation to the modal bracket is a property of argmax assignment. The thesis already imputes by a random draw, precisely because the draw “preserves cross-sectional dispersion” (§3.2.2). With calibrated probabilities the draw reproduces each bracket share, tails included. Weights and draw were two remedies for the same problem; used together they over-corrected it.')]),
  b([r('Aim (ii) is where the two settings differ. ', { bold: true }), r('Weights also change what the trees learn: top-bracket observations count more, so the model may become better at recognising which firms are in the top bracket. "none" gives up this emphasis; "corrected" keeps it in training and then restores calibrated probabilities. Because the prior-shift correction is exact only for a well-specified model, which setting is better is an empirical question, settled on the holdout with the metrics of C4.')]),

  h1('4. Change C2 — TVD on expected shares'),
  h3('What the thesis did'),
  p('Distributional credibility (Total Variation Distance and mean shift, Table 9) was computed after assigning each holdout firm its most probable bracket (argmax). The thesis justified this choice in §4.2.1: random draws would add Monte Carlo noise and make the metrics depend on the seed.'),
  h3('Why this is a problem'),
  p('The argmax rule is not the rule used to build the dataset. TVD therefore evaluated a different object from the one that enters the financing-gap aggregates. Combined with C1, the two choices reinforce each other: the class weights make argmax-based TVD look good (they push enough firms into the rare brackets), while they distort the probabilities that the actual draw uses. The headline TVD of 0.0585 for Model I does not measure the distributional quality of the imputed data.'),
  h3('What the code does now'),
  p('The predicted share of bracket k in group g (overall, wave, country, sector, size) is the average predicted probability of that bracket across the firms in the group:'),
  eq('ŝ_gk = (1 / n_g) · Σ_{i∈g} p̂_ik        s_gk = (1 / n_g) · Σ_{i∈g} 1{k_i = k}        TVD_g = ½ · Σ_k | ŝ_gk − s_gk |'),
  p('ŝ_gk is exactly the share that the random draw produces on average, so this TVD evaluates the imputation actually used, while being deterministic and reproducible — the same property the thesis wanted from argmax. The mean shift is computed in the same way, using the expected bracket index Σ_k k · ŝ_gk.'),
  h3('Worked example'),
  p('Four holdout firms, three brackets (Low, Medium, High):'),
  table([1500, 1800, 1800, 1800, 2126], [
    ['Firm', 'P(Low)', 'P(Medium)', 'P(High)', 'Observed bracket'],
    ['1', '0.70', '0.20', '0.10', 'Low'],
    ['2', '0.60', '0.30', '0.10', 'Low'],
    ['3', '0.20', '0.60', '0.20', 'Medium'],
    ['4', '0.10', '0.30', '0.60', 'High'],
    ['Expected share (column mean)', '0.40', '0.35', '0.25', '—'],
    ['Observed share', '0.50', '0.25', '0.25', '—'],
  ]),
  gap(),
  p('TVD = ½ · (|0.40 − 0.50| + |0.35 − 0.25| + |0.25 − 0.25|) = 0.10. With argmax, the four firms would be assigned Low, Low, Medium, High, giving TVD = 0 — an apparently perfect score that ignores the model’s uncertainty, which the random draw does reproduce (firm 2 is imputed as Medium 30% of the time).'),
  h3('Implementation'),
  b('New function make_dist_prob() in Block 1; Block 8 computes both versions for all groups.'),
  b('Console output, the metrics table exported in Block 11 (CSV and LaTeX) and the exported .dta files report both: “expected_share” (primary) and “argmax” (thesis definition, kept for comparability). The .dta files have a tvd_method column.'),
  b('A table of observed vs expected vs argmax bracket shares (overall) is printed as a calibration check.'),
  b('Accuracy, within-1 accuracy, QWK, macro F1 and the tail-risk rates are still computed on argmax labels, because they measure classification of individual firms, not aggregates.'),
  h3('Effect on results and on model selection'),
  p('The distributional rows of Table 9 change. The model selection rule of §4.5 selects the model with the lowest TVD among those passing the guardrails. For Model II the snapped prediction is deterministic and is the value actually imputed, so its existing TVD is already coherent; the comparison between models should now use the expected-share TVD for Model I. The selection outcome must be re-checked once the pipeline is re-run.'),

  h1('5. Change C3 — Sector and size grouping variables'),
  h3('What the thesis did'),
  p('In the thesis script, the rows “Avg. TVD by sector” and “Avg. TVD by size” of Table 9 were computed by grouping on variables d1 and d2 respectively.'),
  h3('Why this is a problem'),
  p('In SAFE, D1 is firm size (number of employees) and D3 is the sector (thesis Chapter 2). The row labelled “by sector” was therefore computed by size class, and the row labelled “by size” by variable d2, which is not the size-class variable used elsewhere in the thesis (to be checked against the SAFE codebook). The heatmap in Block 12 already used the correct variables (d3_rec for sector, d1_rec for size).'),
  h3('What the code does now'),
  p('Sector is grouped by d3_rec (falling back to d3) and size by d1_rec (falling back to d1), consistently with the heatmap. The variable used is printed next to each row.'),
  h3('Effect on results'),
  p('The thesis value 0.1240 labelled “by sector” is actually a by-size TVD (argmax definition). Both rows must be recomputed.'),

  h1('6. Change C4 — Tail-risk diagnostics consistent with the draw'),
  h3('What the thesis did'),
  p('The tail-risk block of Table 9 (big-mistake rate, top-bin underprediction rate TBU, catastrophic flip rate) was computed on argmax labels. TBU also enters the model selection rule of §4.5 as a guardrail (TBU_m ≤ TBU* + δ_T).'),
  h3('Why this is a problem'),
  p('As with TVD (C2), argmax metrics do not describe the imputed data, which is produced by a random draw. TBU is the clearest case: without class weights the argmax almost never picks the top bracket (its probability is rarely the largest), so argmax-TBU approaches 1 even when the model reproduces the top-bracket share exactly. Keeping the argmax TBU as a guardrail would mechanically reject the calibrated model, for a reason that does not affect the dataset.'),
  h3('What the code does now'),
  p('Each tail metric is replaced by its expectation under the draw Y_i* ~ Categorical(p̂_i), where k_i is firm i’s observed bracket and K the top bracket:'),
  table([3000, 6026], [
    ['Metric', 'Definition'],
    ['E[big mistake rate]', 'mean_i Σ_{k: |k − k_i| ≥ 2} p̂_ik — expected share of firms imputed two or more brackets away'],
    ['E[top-bin underprediction]', 'mean over true-top firms of (1 − p̂_iK) — expected share of top-bracket firms imputed below the top'],
    ['E[catastrophic flip rate]', 'mean_i [ 1{k_i = 1} p̂_iK + 1{k_i = K} p̂_i1 ]'],
    ['Top-bracket share (true / expected / ratio)', 'mean_i 1{k_i = K} vs mean_i p̂_iK. Ratio > 1: the draw over-allocates to the EUR 1.5m bracket (euro gap biased up); < 1: under-allocates.'],
    ['P(top | true top), P(top | true not top)', 'Average top-bracket probability for firms that are / are not in the top bracket. Their gap measures how well the model separates the two groups.'],
    ['AUC top vs rest', 'Probability that a random top-bracket firm gets a higher p̂_iK than a random other firm (Mann–Whitney, ties = ½). 0.5 = no discrimination, 1 = perfect. Insensitive to calibration, so it isolates aim (ii) of the class weights.'],
  ]),
  gap(),
  p('The expected metrics are deterministic (no seed dependence) and equal the average of the corresponding metrics computed on the drawn brackets, averaged over infinitely many draws; this was verified numerically against 400 Monte Carlo draws. The argmax versions remain in the output, labelled “thesis definition”. New functions tail_risk_expected() and auc_binary() in Block 1.'),
  h3('How to read them when comparing "none" and "corrected"'),
  b('Aggregate credibility (aim i): expected-share TVD (C2) and the top-bracket share ratio, which should be close to 1.'),
  b('Tail discrimination (aim ii): AUC top vs rest, and the gap between P(top | true top) and P(top | true not top). If "corrected" gives a clearly higher AUC with a comparable share ratio and TVD, the weights are earning their place; otherwise "none" is preferred as the simpler choice.'),
  h3('Proposed update to the selection rule (thesis §4.5)'),
  p('In the admissible set F of equation (8), the guardrail TBU_m ≤ TBU* + δ_T is evaluated with the expected TBU instead of the argmax TBU. The objective (9) uses the expected-share TVD (C2). The other guardrails (RMSE, MAE on the expected midpoint; QWK and within-1 accuracy on argmax) are unchanged. A natural addition is a guardrail on the top-bracket share ratio, e.g. |ratio − 1| ≤ 0.10, since the top bracket dominates euro aggregates. The selection rule is applied by hand from the exported table; it is not coded in the script.'),

  h1('7. Changes A1 and A2 — Two models: “full” and “common”'),
  h3('What the thesis did'),
  p('A single model was trained on all observed Q8A (waves 11–28) with every question that passed the screening of Block 3, and the same model imputed every missing Q8A: item nonresponse and discouraged firms inside the 2014–2022 window, and all firms in the waves after Q8A was discontinued.'),
  h3('Why this is a problem'),
  p('The screening drops a question only if it is missing in more than 90% of all rows. Post-2022 rows are a minority of the sample, so a question that was discontinued or reworded after 2022 survives the filter. Every post-2022 firm then has the value “MISSING” on that question. In training, “MISSING” meant that the firm did not answer a question it was asked, which is informative (typically smaller, less structured firms); after 2022 it means the question did not exist. The model applies the training meaning to an input pattern it has never seen, and post-2022 predictions shift for reasons unrelated to the firms.'),
  p('The holdout (waves 26–28) uses the full questionnaire, so its metrics cannot reveal the problem.'),
  h3('What the code does now'),
  p('A switch FEATURE_SET in Block 0 selects the model. The script is run twice, once per model:'),
  table([1500, 3700, 3826], [
    ['FEATURE_SET', 'Predictors', 'Rows imputed'],
    ['"full"', 'All questions passing the Block 3 screening (as in the thesis, minus time indices: B1)', 'Missing Q8A in waves where Q8A was asked (DK/NA and discouraged firms)'],
    ['"common"', 'Only questions with status “identical” or “recode” in the question mapping, i.e. asked comparably before and after Q8A was discontinued', 'All firms in the waves after Q8A was discontinued'],
    ['"legacy"', 'All questions (thesis)', 'Every missing Q8A (thesis)'],
  ]),
  gap(),
  p('The last wave with Q8A asked is detected from the data (last wave with any observed Q8A), not hard-coded.'),
  p([r('Question availability table. ', { bold: true }), r('Every run writes a table with, for each candidate question: the share of answers in the waves with and without Q8A, the lowest share across the post waves, and any answer categories that appear only after. From these it suggests a status:')]),
  b([r('drop: ', { bold: true }), r('never answered after Q8A was discontinued, or absent in at least one post wave (for example a question asked only in some rounds).')]),
  b([r('identical (provisional): ', { bold: true }), r('answered in all post waves. Flags are added when the response rate changes by more than 25 percentage points (routing or wording change?) or new answer categories appear (coding change?).')]),
  p([r('Manual mapping file. ', { bold: true }), r('docs/question_mapping.csv (columns: variable, status, note) overrides the automatic suggestion, question by question. It is needed because a reworded question with the same variable name looks “identical” in the data. Status “recode” keeps the question and applies the recode written in harmonise_common() (Block 1) to all waves, so that the coding is the same before and after. The file is currently empty: it must be filled by comparing the SAFE questionnaires of a pre-2022 and a post-2022 wave. The script must be run from the repository root for the relative path to work.')]),
  p([r('Evaluation. ', { bold: true }), r('Because the “common” model is trained only on the comparable questions, its holdout metrics (Block 8) are computed with exactly the information available after 2022. They are the honest out-of-sample evidence for the post-2022 imputations.')]),
  p([r('Outputs. ', { bold: true }), r('All output paths get the suffix _full, _common or _legacy, so the two runs do not overwrite each other. New outputs: the availability table, the list of predictors actually used (for the paper’s appendix), and the holdout probabilities. The imputed dataset now also contains q8a_bin (the bracket) and q8a_source.')]),
  h3('Combine_Models.R (change A2)'),
  p('Run after the two runs. It (1) merges them into the final dataset, with q8a_source = observed / imputed_full / imputed_common, checking that observed values coincide and that no row is imputed twice; (2) compares the two models on the same holdout rows (waves 26–28): observed bracket shares, expected shares of each model, TVD of each model vs the truth and of the common model vs the full model, mean bracket, top-bracket share ratio and AUC, overall, by wave and by country.'),
  h3('How to read the seam check'),
  p('The final dataset uses the full model up to 2022 and the common model afterwards. If the common model systematically shifts bracket shares, the financing gap would show a break at 2022/2023 caused by the change of model, not by the economy. The holdout comparison measures this directly:'),
  b('If TVD(common vs full) is small and the two models have similar TVD vs the truth and top-share ratio, the two-model dataset is used.'),
  b('If not, the common model is used for all waves in the time series (one consistent model), and the full model is kept as a robustness check for 2014–2022.'),
  h3('Effect on results'),
  p('All post-2022 imputations change. In-window imputations change only through B1. Discouraged firms are imputed as before (full model in the window, common model after); their treatment as a separate missingness mechanism is not addressed here.'),

  h1('8. Change B1 — Time indices removed from the predictors'),
  h3('What the thesis did'),
  p('The predictor matrix excluded only the firm identifier and Q8A. The wave index wave_agg therefore entered as a numeric predictor. The original wave variables wave and orig_wave, which have no missing values, also passed the missingness screening and entered as categorical predictors.'),
  h3('Why this is a problem'),
  p('Tree splits are thresholds placed between values seen in training. The highest possible split on wave_agg lies between 27 and 28, so every later wave falls in the same branch as wave 28: the model implicitly assumes that, for given firm characteristics, nothing changed after 2022 — precisely the period of the ECB rate increases and high inflation. For wave and orig_wave, as categories, the post-2022 values are categories never seen in training and receive a default encoding. Neither assumption is stated or testable within the holdout.'),
  h3('What the code does now'),
  p('wave_agg, wave and orig_wave are excluded from the predictors in both models; the script stops if any of them reaches the model. wave_agg is still used for the time split, the evaluation by wave and the merge. The country code d0 stays as a predictor: all countries are present in training, so it does not require extrapolation. The switch USE_TIME_FEATURES = TRUE restores the thesis behaviour.'),
  p('Time variation is to be reintroduced through observed drivers (macro and financial variables: CatboostX), not through a wave index.'),
  h3('Effect on results'),
  p('All imputations and holdout metrics change. Holdout metrics may worsen slightly, because the wave effect captured genuine differences between waves inside the window; this is the price of not extrapolating a wave-28 effect into 2023–2025.'),
  h3('Reproducing the thesis'),
  p('FEATURE_SET = "legacy", USE_TIME_FEATURES = TRUE and CLASS_WEIGHT_MODE = "legacy".'),

  h1('9. What has not changed'),
  b('Sample construction, Q8A cleaning and the missingness screening of Block 3 (now applied after A1/B1). Open issues are listed in section 10.'),
  b('Holdout design: last 20% of observed waves (waves 26–28).'),
  b('Hyper-parameter grid, early stopping, final refit on all observed Q8A.'),
  b('Bracket midpoints, including EUR 1.5 million for the open top bracket.'),
  b('Model II (Catboost_Model_II.R), RF_Old_Method.R and Post_Imputation_Comparison.'),

  h1('10. Open issues identified (not yet implemented)'),
  p('Listed here so that future changes can refer back to them. Each will receive a change ID when implemented.'),
  table([700, 4200, 4126], [
    ['Ref.', 'Issue', 'Planned direction'],
    ['A (rest)', 'The question mapping file is empty: the automatic availability check cannot detect questions reworded under the same variable name.', 'Fill docs/question_mapping.csv from the SAFE questionnaires (pre- and post-2022).'],
    ['B (rest)', 'With time indices removed, nothing in the model captures changes in credit conditions over time.', 'CatboostX: macro and financial drivers, with a parametric component for extrapolation.'],
    ['D', 'Holdout used for screening, grid search, early stopping and final reporting.', 'Separate validation and test blocks; rolling-origin time cross-validation.'],
    ['E', 'From 2024 the reference period of Q7A/Q7B changed from 6 to 3 months; the 2023 pilot split-sample experiment gives an application rate ratio of about 0.8.', 'Estimate a bridge factor from the pilots and apply it to 2024+.'],
    ['F', 'SAFE weights restore employment, not firm counts: Σ w·Gap is an employment-weighted mean, not a euro total.', 'Gross up with Eurostat SBS enterprise counts by country × size × sector.'],
    ['G', 'Uncertainty bands hold the model fixed (no parameter uncertainty); the script producing them is not in the repository.', 'Bootstrap refits and Rubin’s rules; add the script to the repository.'],
  ]),

  h1('11. Version history'),
  table([1300, 1700, 6026], [
    ['Version', 'Date', 'Content'],
    ['1', '25 Oct 2026', 'C1 class weights, C2 expected-share TVD, C3 sector/size grouping variables (Catboost_Model_I.R).'],
    ['2', '28 Oct 2026', 'C4 tail-risk diagnostics in expected form, top-bracket share and AUC; discussion of whether C1 meets the thesis purpose of the weights; proposed update to the §4.5 selection rule.'],
    ['3', '3 Dec 2026', 'A1 two models (full / common) with question availability table and mapping file; A2 Combine_Models.R (final dataset and seam check); B1 time indices removed from predictors.'],
  ]),
];

const doc = new Document({
  styles: {
    default: { document: { run: { font: FONT, size: 21 } } },
    paragraphStyles: [
      { id: 'Heading1', name: 'Heading 1', basedOn: 'Normal', next: 'Normal', quickFormat: true, run: { size: 28, bold: true, color: '2E5C8A', font: FONT }, paragraph: { outlineLevel: 0 } },
      { id: 'Heading2', name: 'Heading 2', basedOn: 'Normal', next: 'Normal', quickFormat: true, run: { size: 24, bold: true, color: '2E5C8A', font: FONT }, paragraph: { outlineLevel: 1 } },
      { id: 'Heading3', name: 'Heading 3', basedOn: 'Normal', next: 'Normal', quickFormat: true, run: { size: 21, bold: true, color: '404040', font: FONT }, paragraph: { outlineLevel: 2 } },
    ]
  },
  numbering: { config: [{ reference: 'bul', levels: [{ level: 0, format: LevelFormat.BULLET, text: '•', alignment: AlignmentType.LEFT, style: { paragraph: { indent: { left: 567, hanging: 283 } } } }] }] },
  sections: [{
    properties: { page: { margin: { top: 1440, bottom: 1440, left: 1440, right: 1440 } } },
    footers: { default: new Footer({ children: [new Paragraph({ alignment: AlignmentType.CENTER, children: [r('Changes vs thesis — page ', { size: 16, color: '777777' }), new TextRun({ children: [PageNumber.CURRENT], size: 16, color: '777777', font: FONT })] })] }) },
    children
  }]
});
Packer.toBuffer(doc).then(buf => fs.writeFileSync(process.argv[2], buf));
