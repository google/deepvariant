---
layout: post
title: "DeepSomatic v1.11: Learning from HG008, an Assembly-Based Somatic Benchmark"
date: 2026-12-01
description: "Using NIST's assembly-based HG008 somatic benchmark, simulated lower-purity training data, and an expanded Panel of Normals, DeepSomatic 1.11 improves calling in long repeats, on germline-altering sites, and on tumor-only and lower-purity samples."
img: "assets/images/2026-12-01-deepsomatic-1-11-hg008/figure5-purity-curves.png"
authors: ["danielecook", "pichuan"]
---

HG008, a NIST somatic benchmark derived from near-complete tumor and normal assemblies, makes it possible to evaluate somatic variants in regions that older truth sets could not reach, mostly indels in long repeats and somatic changes on top of germline variants. Using HG008, we changed how we train DeepSomatic. DeepSomatic 1.11 now calls many of these variants, and is much more accurate for tumor-only and lower-purity samples. Averaged across tumor purities on held-out chr1, tumor-only F1 rises by 18 to 21 points for SNVs and 16 to 34 points for indels, and tumor-normal F1 rises by 2 to 8 points for SNVs and 5 to 12 points for indels.

Two sets of changes drive these improvements. The first comes from HG008: we now train on it, we let it provide the training examples in long repeats, and we fixed how training labels are assigned at sites with more than one alternate allele. The second makes DeepSomatic work better on samples that look like real tumors: simulated lower-purity training data and a new Panel of Normals (PoN) for tumor-only calling.

## Overall Performance

The tabs below summarize the overall performance of DeepSomatic 1.11. Accuracy is evaluated using [Aardvark](https://github.com/PacificBiosciences/aardvark) (v0.10.5) against the NIST HG008-T draft benchmark v0.4 and the repeat-curated SEQC2 and CASTLE truth sets.

<style>
.ds-tabs { border: 1px solid #dadce0; border-radius: 8px; overflow: hidden; margin: 18px 0 26px; background: #fff; box-shadow: 0 1px 4px rgba(0, 0, 0, 0.06); width: max(100%, min(1060px, calc(100vw - 48px))); position: relative; left: 50%; transform: translateX(-50%); }
.ds-tabbar { display: flex; flex-wrap: wrap; background: #f8f9fa; border-bottom: 1px solid #dadce0; padding: 0 8px; gap: 4px; }
.ds-tab { appearance: none; background: transparent; border: 0; border-bottom: 3px solid transparent; padding: 11px 14px; font-size: 14px; font-weight: 600; color: #5f6368; cursor: pointer; transition: color 0.15s, border-color 0.15s; }
.ds-tab:hover { color: #202124; }
.ds-tab[aria-selected="true"] { color: #1a73e8; border-bottom-color: #1a73e8; }
.ds-panel { padding: 16px 18px 8px; }
.ds-panel[hidden] { display: none; }
.ds-panel-intro { font-size: 14px; color: #3c4043; line-height: 1.55; margin: 0 0 14px; }
.ds-subtoggle { display: inline-flex; border: 1px solid #dadce0; border-radius: 6px; overflow: hidden; margin: 0 0 14px; background: #f8f9fa; }
.ds-subbtn { appearance: none; background: transparent; border: 0; padding: 6px 14px; font-size: 13px; font-weight: 600; color: #5f6368; cursor: pointer; }
.ds-subbtn[aria-pressed="true"] { background: #1a73e8; color: #fff; }
.ds-subpanel[hidden] { display: none; }
.ds-table-block { margin: 0 0 18px; }
.ds-table-title { font-size: 14px; font-weight: 700; color: #202124; margin: 0 0 6px; }
.ds-scroll { overflow-x: auto; border: 1px solid #dadce0; border-radius: 6px; }
table.ds-tbl { margin: 0; width: 100%; border: 0; border-collapse: collapse; font-size: 13px; color: #202124; }
table.ds-tbl tr { background: #fff; }
table.ds-tbl tr:nth-child(even) { background: #fafafa; }
table.ds-tbl tr.ds-group-start td { border-top: 2px solid #bdc1c6; }
table.ds-tbl th, table.ds-tbl td { border: 0; border-bottom: 1px solid #eceff1; padding: 6px 7px; white-space: nowrap; text-align: right; }
table.ds-tbl th.ds-col-model, table.ds-tbl td.ds-model { text-align: left; font-weight: 600; color: #202124; }
table.ds-tbl th { background: #f1f3f4; color: #3c4043; font-size: 11px; font-weight: 700; letter-spacing: 0.02em; text-transform: uppercase; border-bottom: 1px solid #dadce0; }
table.ds-tbl td.ds-all-col { background: #f8f9fa; }
.ds-val, .ds-base, .ds-delta { font-family: "Roboto Mono", Menlo, Consolas, monospace; font-size: 12.5px; }
.ds-val { font-weight: 600; color: #202124; }
.ds-base { color: #5f6368; }
.ds-na { color: #80868b; font-style: italic; font-size: 12px; }
.ds-delta { display: inline-block; padding: 1px 4px; border-radius: 3px; font-size: 11.5px; font-weight: 600; }
.ds-pos { background: #e6f4ea; color: #137333; }
.ds-neg { background: #fce8e6; color: #c5221f; }
.ds-neu { background: #f1f3f4; color: #5f6368; }
.ds-speed { background: #e8f0fe; color: #1a73e8; }
.ds-cap { font-size: 12.5px; color: #5f6368; line-height: 1.5; margin: 6px 0 0; }
.ds-cap code { font-size: 11.5px; background: #f1f3f4; border: 0; padding: 1px 4px; }
</style>
<div class="ds-tabs" id="ds-results-tabs" markdown="1">
<div class="ds-tabbar" role="tablist" aria-label="DeepSomatic 1.11 benchmark results" markdown="0">
<button type="button" class="ds-tab" role="tab" aria-selected="true" data-tab="overall">Overall Accuracy (chr1)</button>
<button type="button" class="ds-tab" role="tab" aria-selected="false" data-tab="hs578">Hs578T (Whole Genome)</button>
<button type="button" class="ds-tab" role="tab" aria-selected="false" data-tab="runtime">Whole-Genome Runtime</button>
</div>

<div class="ds-panel" role="tabpanel" data-tab="overall" markdown="1">

<p class="ds-panel-intro" markdown="span">Mean F1 on held-out chr1 averaged over six cell lines (HCC1395, HCC1937, HCC1954, H1437, H2009, and HG008) by tumor purity, with percentage-point change from DeepSomatic 1.10 in parentheses. T-N is tumor-normal, T-O is tumor-only, and Illumina (WGS)[^1] is short-read whole-genome sequencing. 100% purity tumor-only runs use <code>--somatic_min_prob_ratio=0.2</code> (unset at lower purities); Hs578T is held out of training across all chromosomes and reported in the <strong>Hs578T (Whole Genome)</strong> tab.</p>

<div class="ds-table-block" markdown="0">
<div class="ds-table-title">SNV F1</div>
<div class="ds-scroll">
<table class="ds-tbl">
<thead><tr><th class="ds-col-model">Model</th><th>12.5% (n=6)</th><th>25% (n=6)</th><th>50% (n=6)</th><th>75% (n=6)</th><th>100% (n=6)</th><th>All purities (n=30)</th></tr></thead>
<tbody>
<tr><td class="ds-model">Illumina (WGS) T-N</td><td><span class="ds-val">0.668</span> <span class="ds-delta ds-pos">(+12.8)</span></td><td><span class="ds-val">0.868</span> <span class="ds-delta ds-pos">(+6.0)</span></td><td><span class="ds-val">0.946</span> <span class="ds-delta ds-pos">(+1.7)</span></td><td><span class="ds-val">0.964</span> <span class="ds-delta ds-pos">(+0.2)</span></td><td><span class="ds-val">0.971</span> <span class="ds-delta ds-neg">(-0.4)</span></td><td class="ds-all-col"><span class="ds-val">0.883</span> <span class="ds-delta ds-pos">(+4.0)</span></td></tr>
<tr><td class="ds-model">PacBio T-N</td><td><span class="ds-val">0.689</span> <span class="ds-delta ds-pos">(+8.5)</span></td><td><span class="ds-val">0.852</span> <span class="ds-delta ds-pos">(+3.3)</span></td><td><span class="ds-val">0.913</span> <span class="ds-delta ds-pos">(+0.4)</span></td><td><span class="ds-val">0.927</span> <span class="ds-delta ds-neg">(-0.3)</span></td><td><span class="ds-val">0.965</span> <span class="ds-delta ds-neg">(-0.3)</span></td><td class="ds-all-col"><span class="ds-val">0.869</span> <span class="ds-delta ds-pos">(+2.3)</span></td></tr>
<tr><td class="ds-model">ONT T-N</td><td><span class="ds-val">0.512</span> <span class="ds-delta ds-pos">(+19.9)</span></td><td><span class="ds-val">0.767</span> <span class="ds-delta ds-pos">(+14.0)</span></td><td><span class="ds-val">0.893</span> <span class="ds-delta ds-pos">(+5.8)</span></td><td><span class="ds-val">0.917</span> <span class="ds-delta ds-pos">(+1.7)</span></td><td><span class="ds-val">0.939</span> <span class="ds-delta ds-neg">(-0.1)</span></td><td class="ds-all-col"><span class="ds-val">0.806</span> <span class="ds-delta ds-pos">(+8.3)</span></td></tr>
<tr class="ds-group-start"><td class="ds-model">Illumina (WGS) T-O</td><td><span class="ds-val">0.530</span> <span class="ds-delta ds-pos">(+19.5)</span></td><td><span class="ds-val">0.727</span> <span class="ds-delta ds-pos">(+25.6)</span></td><td><span class="ds-val">0.758</span> <span class="ds-delta ds-pos">(+23.6)</span></td><td><span class="ds-val">0.717</span> <span class="ds-delta ds-pos">(+17.8)</span></td><td><span class="ds-val">0.782</span> <span class="ds-delta ds-pos">(+18.2)</span></td><td class="ds-all-col"><span class="ds-val">0.703</span> <span class="ds-delta ds-pos">(+21.0)</span></td></tr>
<tr><td class="ds-model">PacBio T-O</td><td><span class="ds-val">0.662</span> <span class="ds-delta ds-pos">(+21.6)</span></td><td><span class="ds-val">0.767</span> <span class="ds-delta ds-pos">(+23.8)</span></td><td><span class="ds-val">0.799</span> <span class="ds-delta ds-pos">(+23.4)</span></td><td><span class="ds-val">0.793</span> <span class="ds-delta ds-pos">(+21.9)</span></td><td><span class="ds-val">0.732</span> <span class="ds-delta ds-pos">(+8.3)</span></td><td class="ds-all-col"><span class="ds-val">0.751</span> <span class="ds-delta ds-pos">(+19.8)</span></td></tr>
<tr><td class="ds-model">ONT T-O</td><td><span class="ds-val">0.456</span> <span class="ds-delta ds-pos">(+19.5)</span></td><td><span class="ds-val">0.666</span> <span class="ds-delta ds-pos">(+24.8)</span></td><td><span class="ds-val">0.744</span> <span class="ds-delta ds-pos">(+22.4)</span></td><td><span class="ds-val">0.706</span> <span class="ds-delta ds-pos">(+15.0)</span></td><td><span class="ds-val">0.729</span> <span class="ds-delta ds-pos">(+9.1)</span></td><td class="ds-all-col"><span class="ds-val">0.660</span> <span class="ds-delta ds-pos">(+18.2)</span></td></tr>
</tbody>
</table>
</div>
<p class="ds-cap"><strong>Table 1:</strong> Mean SNV F1 on held-out chr1 by purity (change from 1.10 in percentage points in parentheses).</p>
</div>

<div class="ds-table-block" markdown="0">
<div class="ds-table-title">Indel F1</div>
<div class="ds-scroll">
<table class="ds-tbl">
<thead><tr><th class="ds-col-model">Model</th><th>12.5% (n=6)</th><th>25% (n=6)</th><th>50% (n=6)</th><th>75% (n=6)</th><th>100% (n=6)</th><th>All purities (n=30)</th></tr></thead>
<tbody>
<tr><td class="ds-model">Illumina (WGS) T-N</td><td><span class="ds-val">0.497</span> <span class="ds-delta ds-pos">(+20.9)</span></td><td><span class="ds-val">0.775</span> <span class="ds-delta ds-pos">(+20.0)</span></td><td><span class="ds-val">0.892</span> <span class="ds-delta ds-pos">(+10.7)</span></td><td><span class="ds-val">0.914</span> <span class="ds-delta ds-pos">(+6.4)</span></td><td><span class="ds-val">0.914</span> <span class="ds-delta ds-pos">(+3.9)</span></td><td class="ds-all-col"><span class="ds-val">0.798</span> <span class="ds-delta ds-pos">(+12.4)</span></td></tr>
<tr><td class="ds-model">PacBio T-N</td><td><span class="ds-val">0.325</span> <span class="ds-delta ds-pos">(+20.7)</span></td><td><span class="ds-val">0.534</span> <span class="ds-delta ds-pos">(+10.5)</span></td><td><span class="ds-val">0.733</span> <span class="ds-delta ds-pos">(+4.0)</span></td><td><span class="ds-val">0.822</span> <span class="ds-delta ds-pos">(+4.2)</span></td><td><span class="ds-val">0.867</span> <span class="ds-delta ds-pos">(+3.6)</span></td><td class="ds-all-col"><span class="ds-val">0.656</span> <span class="ds-delta ds-pos">(+8.6)</span></td></tr>
<tr><td class="ds-model">ONT T-N</td><td><span class="ds-val">0.140</span> <span class="ds-delta ds-pos">(+8.1)</span></td><td><span class="ds-val">0.406</span> <span class="ds-delta ds-pos">(+10.4)</span></td><td><span class="ds-val">0.624</span> <span class="ds-delta ds-pos">(+6.6)</span></td><td><span class="ds-val">0.708</span> <span class="ds-delta ds-pos">(+1.7)</span></td><td><span class="ds-val">0.752</span> <span class="ds-delta ds-neg">(-0.9)</span></td><td class="ds-all-col"><span class="ds-val">0.526</span> <span class="ds-delta ds-pos">(+5.2)</span></td></tr>
<tr class="ds-group-start"><td class="ds-model">Illumina (WGS) T-O</td><td><span class="ds-val">0.292</span> <span class="ds-delta ds-pos">(+22.1)</span></td><td><span class="ds-val">0.492</span> <span class="ds-delta ds-pos">(+35.6)</span></td><td><span class="ds-val">0.543</span> <span class="ds-delta ds-pos">(+37.4)</span></td><td><span class="ds-val">0.533</span> <span class="ds-delta ds-pos">(+34.0)</span></td><td><span class="ds-val">0.605</span> <span class="ds-delta ds-pos">(+40.3)</span></td><td class="ds-all-col"><span class="ds-val">0.493</span> <span class="ds-delta ds-pos">(+33.9)</span></td></tr>
<tr><td class="ds-model">PacBio T-O</td><td><span class="ds-val">0.254</span> <span class="ds-delta ds-pos">(+20.7)</span></td><td><span class="ds-val">0.398</span> <span class="ds-delta ds-pos">(+19.7)</span></td><td><span class="ds-val">0.527</span> <span class="ds-delta ds-pos">(+16.9)</span></td><td><span class="ds-val">0.581</span> <span class="ds-delta ds-pos">(+15.2)</span></td><td><span class="ds-val">0.515</span> <span class="ds-delta ds-pos">(+7.6)</span></td><td class="ds-all-col"><span class="ds-val">0.455</span> <span class="ds-delta ds-pos">(+16.0)</span></td></tr>
<tr><td class="ds-model">ONT T-O</td><td><span class="ds-val">0.112</span> <span class="ds-delta ds-pos">(+9.2)</span></td><td><span class="ds-val">0.283</span> <span class="ds-delta ds-pos">(+19.4)</span></td><td><span class="ds-val">0.425</span> <span class="ds-delta ds-pos">(+21.2)</span></td><td><span class="ds-val">0.470</span> <span class="ds-delta ds-pos">(+19.3)</span></td><td><span class="ds-val">0.481</span> <span class="ds-delta ds-pos">(+20.8)</span></td><td class="ds-all-col"><span class="ds-val">0.354</span> <span class="ds-delta ds-pos">(+18.0)</span></td></tr>
</tbody>
</table>
</div>
<p class="ds-cap"><strong>Table 2:</strong> Mean indel F1 on held-out chr1 by purity (change from 1.10 in percentage points in parentheses).</p>
</div>

</div>

<div class="ds-panel" role="tabpanel" data-tab="hs578" hidden="" markdown="0">
<p class="ds-panel-intro">Whole-genome F1 on the completely held-out Hs578T cell line (11,595 truth SNVs and 773 truth indels), with percentage-point change from DeepSomatic 1.10 in parentheses. Illumina (WGS) and PacBio include simulated purity titrations, while ONT is reported at 100% purity only due to lower sequencing depth. 100% purity tumor-only runs use <code>--somatic_min_prob_ratio=0.2</code> (unset at lower purities).</p>
<p class="ds-panel-intro">Because DeepSomatic 1.11 was trained to call reliably across purities (12.5% to 75%), its tumor-normal models are more sensitive to low-VAF support: at 100% purity on Hs578T, tumor-normal indel recall rises on every platform (and SNV recall rises on Illumina (WGS) and PacBio), but unfiltered tumor-normal precision drops due to additional low-confidence (<code>GQ &lt; 10</code>) calls. The tables below default to <code>PASS</code> calls filtered at <code>FORMAT/GQ &gt;= 10</code> (applied to both releases) to show how quality filtering improves precision in exchange for recall, raising 100% purity F1 on most tumor-normal and long-read tumor-only rows (while lowering F1 at 12.5% to 25% purity and on Illumina (WGS) tumor-only calls); use the toggle to view unfiltered calls (see <a href="#filtering-and-parameter-settings">Filtering and Parameter Settings</a> for the <code>bcftools</code> command and tradeoffs).</p>
<div class="ds-subtoggle" role="group" aria-label="Hs578T confidence filter">
<button type="button" class="ds-subbtn" aria-pressed="true" data-sub="gq10">FORMAT/GQ &gt;= 10</button>
<button type="button" class="ds-subbtn" aria-pressed="false" data-sub="unfiltered">Unfiltered</button>
</div>
<div class="ds-subpanel" data-sub="gq10">
<div class="ds-table-block">
<div class="ds-table-title">SNV F1 (Hs578T, whole genome, GQ &gt;= 10)</div>
<div class="ds-scroll">
<table class="ds-tbl">
<thead><tr><th class="ds-col-model">Model</th><th>12.5%</th><th>25%</th><th>50%</th><th>75%</th><th>100%</th><th>All purities</th></tr></thead>
<tbody>
<tr><td class="ds-model">Illumina (WGS) T-N</td><td><span class="ds-val">0.295</span> <span class="ds-delta ds-pos">(+15.9)</span></td><td><span class="ds-val">0.658</span> <span class="ds-delta ds-pos">(+20.1)</span></td><td><span class="ds-val">0.874</span> <span class="ds-delta ds-pos">(+10.0)</span></td><td><span class="ds-val">0.920</span> <span class="ds-delta ds-pos">(+5.6)</span></td><td><span class="ds-val">0.940</span> <span class="ds-delta ds-pos">(+1.8)</span></td><td class="ds-all-col"><span class="ds-val">0.738</span> <span class="ds-delta ds-pos">(+10.7)</span></td></tr>
<tr><td class="ds-model">PacBio T-N</td><td><span class="ds-val">0.218</span> <span class="ds-delta ds-pos">(+13.9)</span></td><td><span class="ds-val">0.533</span> <span class="ds-delta ds-pos">(+16.4)</span></td><td><span class="ds-val">0.830</span> <span class="ds-delta ds-pos">(+6.7)</span></td><td><span class="ds-val">0.904</span> <span class="ds-delta ds-pos">(+3.1)</span></td><td><span class="ds-val">0.954</span> <span class="ds-delta ds-pos">(+1.5)</span></td><td class="ds-all-col"><span class="ds-val">0.688</span> <span class="ds-delta ds-pos">(+8.3)</span></td></tr>
<tr><td class="ds-model">ONT T-N</td><td><span class="ds-na">n/a</span></td><td><span class="ds-na">n/a</span></td><td><span class="ds-na">n/a</span></td><td><span class="ds-na">n/a</span></td><td><span class="ds-val">0.915</span> <span class="ds-delta ds-neg">(-0.6)</span></td><td class="ds-all-col"><span class="ds-na">n/a</span></td></tr>
<tr class="ds-group-start"><td class="ds-model">Illumina (WGS) T-O</td><td><span class="ds-val">0.187</span> <span class="ds-delta ds-pos">(+7.8)</span></td><td><span class="ds-val">0.425</span> <span class="ds-delta ds-pos">(+16.4)</span></td><td><span class="ds-val">0.607</span> <span class="ds-delta ds-pos">(+20.2)</span></td><td><span class="ds-val">0.608</span> <span class="ds-delta ds-pos">(+15.5)</span></td><td><span class="ds-val">0.653</span> <span class="ds-delta ds-pos">(+16.4)</span></td><td class="ds-all-col"><span class="ds-val">0.496</span> <span class="ds-delta ds-pos">(+15.3)</span></td></tr>
<tr><td class="ds-model">PacBio T-O</td><td><span class="ds-val">0.341</span> <span class="ds-delta ds-pos">(+18.7)</span></td><td><span class="ds-val">0.585</span> <span class="ds-delta ds-pos">(+29.2)</span></td><td><span class="ds-val">0.732</span> <span class="ds-delta ds-pos">(+32.0)</span></td><td><span class="ds-val">0.772</span> <span class="ds-delta ds-pos">(+32.9)</span></td><td><span class="ds-val">0.678</span> <span class="ds-delta ds-pos">(+16.5)</span></td><td class="ds-all-col"><span class="ds-val">0.622</span> <span class="ds-delta ds-pos">(+25.9)</span></td></tr>
<tr><td class="ds-model">ONT T-O</td><td><span class="ds-na">n/a</span></td><td><span class="ds-na">n/a</span></td><td><span class="ds-na">n/a</span></td><td><span class="ds-na">n/a</span></td><td><span class="ds-val">0.702</span> <span class="ds-delta ds-pos">(+18.0)</span></td><td class="ds-all-col"><span class="ds-na">n/a</span></td></tr>
</tbody>
</table>
</div>
<p class="ds-cap"><strong>Table 3:</strong> Whole-genome SNV F1 on Hs578T with <code>PASS</code> and <code>FORMAT/GQ &gt;= 10</code> (change from 1.10 at <code>GQ &gt;= 10</code> in percentage points in parentheses).</p>
</div>
<div class="ds-table-block">
<div class="ds-table-title">Indel F1 (Hs578T, whole genome, GQ &gt;= 10)</div>
<div class="ds-scroll">
<table class="ds-tbl">
<thead><tr><th class="ds-col-model">Model</th><th>12.5%</th><th>25%</th><th>50%</th><th>75%</th><th>100%</th><th>All purities</th></tr></thead>
<tbody>
<tr><td class="ds-model">Illumina (WGS) T-N</td><td><span class="ds-val">0.168</span> <span class="ds-delta ds-pos">(+12.5)</span></td><td><span class="ds-val">0.503</span> <span class="ds-delta ds-pos">(+26.0)</span></td><td><span class="ds-val">0.814</span> <span class="ds-delta ds-pos">(+21.3)</span></td><td><span class="ds-val">0.879</span> <span class="ds-delta ds-pos">(+11.2)</span></td><td><span class="ds-val">0.913</span> <span class="ds-delta ds-pos">(+1.7)</span></td><td class="ds-all-col"><span class="ds-val">0.655</span> <span class="ds-delta ds-pos">(+14.5)</span></td></tr>
<tr><td class="ds-model">PacBio T-N</td><td><span class="ds-val">0.070</span> <span class="ds-delta ds-pos">(+5.9)</span></td><td><span class="ds-val">0.207</span> <span class="ds-delta ds-pos">(+12.5)</span></td><td><span class="ds-val">0.601</span> <span class="ds-delta ds-pos">(+12.7)</span></td><td><span class="ds-val">0.780</span> <span class="ds-delta ds-pos">(+4.7)</span></td><td><span class="ds-val">0.861</span> <span class="ds-delta ds-neg">(-5.1)</span></td><td class="ds-all-col"><span class="ds-val">0.504</span> <span class="ds-delta ds-pos">(+6.1)</span></td></tr>
<tr><td class="ds-model">ONT T-N</td><td><span class="ds-na">n/a</span></td><td><span class="ds-na">n/a</span></td><td><span class="ds-na">n/a</span></td><td><span class="ds-na">n/a</span></td><td><span class="ds-val">0.682</span> <span class="ds-delta ds-pos">(+1.0)</span></td><td class="ds-all-col"><span class="ds-na">n/a</span></td></tr>
<tr class="ds-group-start"><td class="ds-model">Illumina (WGS) T-O</td><td><span class="ds-val">0.069</span> <span class="ds-delta ds-pos">(+5.6)</span></td><td><span class="ds-val">0.248</span> <span class="ds-delta ds-pos">(+19.5)</span></td><td><span class="ds-val">0.411</span> <span class="ds-delta ds-pos">(+28.9)</span></td><td><span class="ds-val">0.343</span> <span class="ds-delta ds-pos">(+19.9)</span></td><td><span class="ds-val">0.265</span> <span class="ds-delta ds-pos">(+12.5)</span></td><td class="ds-all-col"><span class="ds-val">0.267</span> <span class="ds-delta ds-pos">(+17.3)</span></td></tr>
<tr><td class="ds-model">PacBio T-O</td><td><span class="ds-val">0.099</span> <span class="ds-delta ds-pos">(+8.5)</span></td><td><span class="ds-val">0.232</span> <span class="ds-delta ds-pos">(+19.1)</span></td><td><span class="ds-val">0.489</span> <span class="ds-delta ds-pos">(+32.2)</span></td><td><span class="ds-val">0.544</span> <span class="ds-delta ds-pos">(+29.5)</span></td><td><span class="ds-val">0.418</span> <span class="ds-delta ds-pos">(+10.5)</span></td><td class="ds-all-col"><span class="ds-val">0.357</span> <span class="ds-delta ds-pos">(+20.0)</span></td></tr>
<tr><td class="ds-model">ONT T-O</td><td><span class="ds-na">n/a</span></td><td><span class="ds-na">n/a</span></td><td><span class="ds-na">n/a</span></td><td><span class="ds-na">n/a</span></td><td><span class="ds-val">0.356</span> <span class="ds-delta ds-pos">(+23.5)</span></td><td class="ds-all-col"><span class="ds-na">n/a</span></td></tr>
</tbody>
</table>
</div>
<p class="ds-cap"><strong>Table 4:</strong> Whole-genome indel F1 on Hs578T with <code>PASS</code> and <code>FORMAT/GQ &gt;= 10</code> (change from 1.10 at <code>GQ &gt;= 10</code> in percentage points in parentheses).</p>
</div>
</div>
<div class="ds-subpanel" data-sub="unfiltered" hidden="">
<div class="ds-table-block">
<div class="ds-table-title">SNV F1 (Hs578T, whole genome)</div>
<div class="ds-scroll">
<table class="ds-tbl">
<thead><tr><th class="ds-col-model">Model</th><th>12.5%</th><th>25%</th><th>50%</th><th>75%</th><th>100%</th><th>All purities</th></tr></thead>
<tbody>
<tr><td class="ds-model">Illumina (WGS) T-N</td><td><span class="ds-val">0.376</span> <span class="ds-delta ds-pos">(+12.2)</span></td><td><span class="ds-val">0.684</span> <span class="ds-delta ds-pos">(+8.5)</span></td><td><span class="ds-val">0.865</span> <span class="ds-delta ds-pos">(+1.5)</span></td><td><span class="ds-val">0.899</span> <span class="ds-delta ds-neg">(-1.2)</span></td><td><span class="ds-val">0.927</span> <span class="ds-delta ds-neg">(-2.1)</span></td><td class="ds-all-col"><span class="ds-val">0.750</span> <span class="ds-delta ds-pos">(+3.8)</span></td></tr>
<tr><td class="ds-model">PacBio T-N</td><td><span class="ds-val">0.427</span> <span class="ds-delta ds-pos">(+12.2)</span></td><td><span class="ds-val">0.729</span> <span class="ds-delta ds-pos">(+10.4)</span></td><td><span class="ds-val">0.898</span> <span class="ds-delta ds-pos">(+2.7)</span></td><td><span class="ds-val">0.922</span> <span class="ds-delta ds-neg">(-0.3)</span></td><td><span class="ds-val">0.945</span> <span class="ds-delta ds-neg">(-1.7)</span></td><td class="ds-all-col"><span class="ds-val">0.784</span> <span class="ds-delta ds-pos">(+4.7)</span></td></tr>
<tr><td class="ds-model">ONT T-N</td><td><span class="ds-na">n/a</span></td><td><span class="ds-na">n/a</span></td><td><span class="ds-na">n/a</span></td><td><span class="ds-na">n/a</span></td><td><span class="ds-val">0.923</span> <span class="ds-delta ds-neg">(-2.2)</span></td><td class="ds-all-col"><span class="ds-na">n/a</span></td></tr>
<tr class="ds-group-start"><td class="ds-model">Illumina (WGS) T-O</td><td><span class="ds-val">0.226</span> <span class="ds-delta ds-pos">(+13.6)</span></td><td><span class="ds-val">0.436</span> <span class="ds-delta ds-pos">(+23.7)</span></td><td><span class="ds-val">0.598</span> <span class="ds-delta ds-pos">(+29.5)</span></td><td><span class="ds-val">0.641</span> <span class="ds-delta ds-pos">(+29.3)</span></td><td><span class="ds-val">0.676</span> <span class="ds-delta ds-pos">(+26.6)</span></td><td class="ds-all-col"><span class="ds-val">0.516</span> <span class="ds-delta ds-pos">(+24.5)</span></td></tr>
<tr><td class="ds-model">PacBio T-O</td><td><span class="ds-val">0.326</span> <span class="ds-delta ds-pos">(+17.3)</span></td><td><span class="ds-val">0.558</span> <span class="ds-delta ds-pos">(+27.3)</span></td><td><span class="ds-val">0.673</span> <span class="ds-delta ds-pos">(+27.5)</span></td><td><span class="ds-val">0.688</span> <span class="ds-delta ds-pos">(+26.2)</span></td><td><span class="ds-val">0.608</span> <span class="ds-delta ds-pos">(+11.4)</span></td><td class="ds-all-col"><span class="ds-val">0.570</span> <span class="ds-delta ds-pos">(+21.9)</span></td></tr>
<tr><td class="ds-model">ONT T-O</td><td><span class="ds-na">n/a</span></td><td><span class="ds-na">n/a</span></td><td><span class="ds-na">n/a</span></td><td><span class="ds-na">n/a</span></td><td><span class="ds-val">0.659</span> <span class="ds-delta ds-pos">(+14.4)</span></td><td class="ds-all-col"><span class="ds-na">n/a</span></td></tr>
</tbody>
</table>
</div>
<p class="ds-cap"><strong>Table 5:</strong> Unfiltered whole-genome SNV F1 on Hs578T (change from 1.10 in percentage points in parentheses).</p>
</div>
<div class="ds-table-block">
<div class="ds-table-title">Indel F1 (Hs578T, whole genome)</div>
<div class="ds-scroll">
<table class="ds-tbl">
<thead><tr><th class="ds-col-model">Model</th><th>12.5%</th><th>25%</th><th>50%</th><th>75%</th><th>100%</th><th>All purities</th></tr></thead>
<tbody>
<tr><td class="ds-model">Illumina (WGS) T-N</td><td><span class="ds-val">0.236</span> <span class="ds-delta ds-pos">(+14.4)</span></td><td><span class="ds-val">0.532</span> <span class="ds-delta ds-pos">(+18.9)</span></td><td><span class="ds-val">0.813</span> <span class="ds-delta ds-pos">(+10.5)</span></td><td><span class="ds-val">0.832</span> <span class="ds-delta ds-neg">(-1.9)</span></td><td><span class="ds-val">0.842</span> <span class="ds-delta ds-neg">(-8.3)</span></td><td class="ds-all-col"><span class="ds-val">0.651</span> <span class="ds-delta ds-pos">(+6.7)</span></td></tr>
<tr><td class="ds-model">PacBio T-N</td><td><span class="ds-val">0.104</span> <span class="ds-delta ds-pos">(+7.6)</span></td><td><span class="ds-val">0.258</span> <span class="ds-delta ds-pos">(+10.1)</span></td><td><span class="ds-val">0.645</span> <span class="ds-delta ds-pos">(+6.8)</span></td><td><span class="ds-val">0.757</span> <span class="ds-delta ds-neg">(-5.3)</span></td><td><span class="ds-val">0.751</span> <span class="ds-delta ds-neg">(-15.2)</span></td><td class="ds-all-col"><span class="ds-val">0.503</span> <span class="ds-delta ds-pos">(+0.8)</span></td></tr>
<tr><td class="ds-model">ONT T-N</td><td><span class="ds-na">n/a</span></td><td><span class="ds-na">n/a</span></td><td><span class="ds-na">n/a</span></td><td><span class="ds-na">n/a</span></td><td><span class="ds-val">0.489</span> <span class="ds-delta ds-neg">(-21.1)</span></td><td class="ds-all-col"><span class="ds-na">n/a</span></td></tr>
<tr class="ds-group-start"><td class="ds-model">Illumina (WGS) T-O</td><td><span class="ds-val">0.085</span> <span class="ds-delta ds-pos">(+7.6)</span></td><td><span class="ds-val">0.250</span> <span class="ds-delta ds-pos">(+22.2)</span></td><td><span class="ds-val">0.406</span> <span class="ds-delta ds-pos">(+35.7)</span></td><td><span class="ds-val">0.413</span> <span class="ds-delta ds-pos">(+35.3)</span></td><td><span class="ds-val">0.414</span> <span class="ds-delta ds-pos">(+35.5)</span></td><td class="ds-all-col"><span class="ds-val">0.314</span> <span class="ds-delta ds-pos">(+27.3)</span></td></tr>
<tr><td class="ds-model">PacBio T-O</td><td><span class="ds-val">0.078</span> <span class="ds-delta ds-pos">(+6.4)</span></td><td><span class="ds-val">0.192</span> <span class="ds-delta ds-pos">(+15.2)</span></td><td><span class="ds-val">0.377</span> <span class="ds-delta ds-pos">(+21.6)</span></td><td><span class="ds-val">0.403</span> <span class="ds-delta ds-pos">(+16.9)</span></td><td><span class="ds-val">0.301</span> <span class="ds-delta ds-pos">(+0.1)</span></td><td class="ds-all-col"><span class="ds-val">0.270</span> <span class="ds-delta ds-pos">(+12.1)</span></td></tr>
<tr><td class="ds-model">ONT T-O</td><td><span class="ds-na">n/a</span></td><td><span class="ds-na">n/a</span></td><td><span class="ds-na">n/a</span></td><td><span class="ds-na">n/a</span></td><td><span class="ds-val">0.290</span> <span class="ds-delta ds-pos">(+16.9)</span></td><td class="ds-all-col"><span class="ds-na">n/a</span></td></tr>
</tbody>
</table>
</div>
<p class="ds-cap"><strong>Table 6:</strong> Unfiltered whole-genome indel F1 on Hs578T (change from 1.10 in percentage points in parentheses).</p>
</div>
</div>
</div>

<div class="ds-panel" role="tabpanel" data-tab="runtime" hidden="" markdown="0">
<p class="ds-panel-intro">DeepSomatic 1.11 runs 11% to 58% faster end to end across all six retrained whole-genome models (<code>make_examples</code>, <code>call_variants</code>, and <code>postprocess_variants</code>), driven mainly by 34% to 72% faster <code>make_examples</code> and faster <code>call_variants</code> on long-read tumor-normal runs. Times are 5-run means on whole-genome HCC1395 (100% purity) on a single Google Cloud <code>n2-standard-96</code> CPU-only VM (96 vCPUs, 384 GB RAM, 0 GPUs).</p>
<div class="ds-table-block">
<div class="ds-table-title">Whole-Genome End-to-End Runtime (HCC1395, 100% purity)</div>
<div class="ds-scroll">
<table class="ds-tbl">
<thead><tr><th class="ds-col-model">Model</th><th>DeepSomatic 1.10</th><th>DeepSomatic 1.11</th><th>Change</th></tr></thead>
<tbody>
<tr><td class="ds-model">Illumina (WGS) T-N</td><td class="ds-base">2h 15m</td><td class="ds-val">1h 42m</td><td><span class="ds-val">-33m</span> <span class="ds-delta ds-speed">(-24%)</span></td></tr>
<tr><td class="ds-model">PacBio T-N</td><td class="ds-base">3h 36m</td><td class="ds-val">2h 06m</td><td><span class="ds-val">-1h 31m</span> <span class="ds-delta ds-speed">(-42%)</span></td></tr>
<tr><td class="ds-model">ONT T-N</td><td class="ds-base">4h 07m</td><td class="ds-val">1h 45m</td><td><span class="ds-val">-2h 22m</span> <span class="ds-delta ds-speed">(-58%)</span></td></tr>
<tr class="ds-group-start"><td class="ds-model">Illumina (WGS) T-O</td><td class="ds-base">1h 31m</td><td class="ds-val">1h 21m</td><td><span class="ds-val">-10m</span> <span class="ds-delta ds-speed">(-11%)</span></td></tr>
<tr><td class="ds-model">PacBio T-O</td><td class="ds-base">2h 24m</td><td class="ds-val">1h 58m</td><td><span class="ds-val">-26m</span> <span class="ds-delta ds-speed">(-18%)</span></td></tr>
<tr><td class="ds-model">ONT T-O</td><td class="ds-base">2h 40m</td><td class="ds-val">2h 11m</td><td><span class="ds-val">-29m</span> <span class="ds-delta ds-speed">(-18%)</span></td></tr>
</tbody>
</table>
</div>
<p class="ds-cap"><strong>Table 7:</strong> Mean end-to-end wall time (percent change from 1.10 in parentheses, computed from unrounded seconds).</p>
</div>
</div>
</div>
<script>
(function() {
  var root = document.getElementById("ds-results-tabs");
  if (!root) { return; }
  var tabs = root.querySelectorAll(".ds-tab");
  var panels = root.querySelectorAll(".ds-panel");
  for (var i = 0; i < tabs.length; i++) {
    tabs[i].addEventListener("click", function() {
      var target = this.getAttribute("data-tab");
      for (var j = 0; j < tabs.length; j++) {
        var active = tabs[j].getAttribute("data-tab") === target;
        tabs[j].setAttribute("aria-selected", active ? "true" : "false");
        panels[j].hidden = !active;
      }
    });
  }
  var subbtns = root.querySelectorAll(".ds-subbtn");
  var subpanels = root.querySelectorAll(".ds-subpanel");
  for (var k = 0; k < subbtns.length; k++) {
    subbtns[k].addEventListener("click", function() {
      var target = this.getAttribute("data-sub");
      for (var m = 0; m < subbtns.length; m++) {
        var active = subbtns[m].getAttribute("data-sub") === target;
        subbtns[m].setAttribute("aria-pressed", active ? "true" : "false");
        subpanels[m].hidden = !active;
      }
    });
  }
})();
</script>

## Integrating HG008

In May of 2026, a new somatic benchmarking dataset was published with the release of the "[A complete human pancreatic cancer genome](https://www.biorxiv.org/content/10.64898/2026.05.01.722316v3)" preprint on bioRxiv. This manuscript describes the generation of telomere-to-telomere (T2T) haplotype-resolved assemblies of a pancreatic ductal adenocarcinoma (PDAC) cell line (HG008-T) and its paired normal sample (HG008-N).

By relying on a donor-specific assembly (DSA), the benchmark extends the regions where somatic variants can be detected into repetitive sequences such as homopolymers (HPs) and tandem repeats (TRs). It also resolves somatic variants that alter germline variants, which we cover in their own section below. As shown in **Figure 1**, SNVs are distributed similarly across homopolymer lengths in both truth sets, but indels are not: 71% of HG008 truth indels sit in homopolymers of 10 bp or longer, compared with 10% in SEQC2 (HCC1395).

![Figure 1: Distribution of variants by homopolymer length]({{ site.baseurl }}/assets/images/2026-12-01-deepsomatic-1-11-hg008/figure1-truth-homopolymers.png)

_**Figure 1: Distribution of variants by homopolymer length** from the SEQC2 (HCC1395) and HG008 benchmarking datasets. Top: the distribution of SNVs found in homopolymers. Bottom: the distribution of indel variants by homopolymer length._

Given the difference in methods used to construct the SEQC2 + CASTLE[^2] truth datasets and the HG008 truth dataset, the SEQC2 + CASTLE truth sets likely have limited coverage of somatic variants in longer HPs and TRs, so real variants there may be labeled as reference by our training pipeline. Therefore, we decided to filter these repetitive regions out from SEQC2 + CASTLE, and allow HG008 to provide training examples for these types of variants.

To identify which HP and TR regions to filter from our SEQC2 + CASTLE datasets, we trained a model using only HG008, ran it on the SEQC2 + CASTLE cell lines, and then identified the cutoffs that maximize Youden's J (% FP removed - % TP lost) on chr2-4 (**Figure 2**). This metric allows us to retain a good mixture of somatic labels from SEQC2 + CASTLE while filtering beyond a threshold where they appear to fail in capturing variants. Youden's J peaks at 12 bp for PacBio and 10 bp for ONT homopolymers. We chose a cutoff of 14 bp, slightly above those peaks, because it keeps more of the SEQC2 + CASTLE true positives. For tandem repeats we selected a cutoff of 15 bp, which is the peak for PacBio and within 1 bp of the peak for ONT. The consequence is that, for repeats at or above these cutoffs, our model trains only on HG008 data. The alternative would be models that cannot call these variants at all.

![Figure 2: Selecting repeat-length cutoffs with Youden's J]({{ site.baseurl }}/assets/images/2026-12-01-deepsomatic-1-11-hg008/figure2-repeat-thresholds.png)

_**Figure 2: Selecting repeat-length cutoffs with Youden's J.** These plots show Youden's J (higher is better) at each candidate cutoff for homopolymer length (left) and tandem repeat length (right), on SEQC2 + CASTLE cell lines (chr2, chr3, chr4) using a model trained only on HG008._

As a result of these changes, we observe that our DeepSomatic 1.11 release achieves higher F1 scores on longer repeat variants than the prior release (**Figure 3**).

![Figure 3: Better performance on repeat variants]({{ site.baseurl }}/assets/images/2026-12-01-deepsomatic-1-11-hg008/figure3-repeat-accuracy.png)

_**Figure 3: Better performance on repeat variants:** DeepSomatic 1.11 improves tumor-normal indel F1 for the PacBio and ONT models on HG008 across homopolymer length (top) and tandem repeat length (bottom), at 100% tumor purity._

## Somatic Variants That Alter Germline Variants

A donor-specific assembly works well to resolve somatic variants that fall on a germline variant, where the tumor allele differs from both the reference and the inherited allele. HG008 contains thousands of these, most of them indels, while the SEQC2 truth set contains almost none: on chr1, 300 HG008 truth indels lie within 5 bp of a germline variant, compared with 4 in HCC1395. HG008 is built from a donor-specific assembly, so it can resolve these variants.

These variants were not in our earlier training data. Two things changed in DeepSomatic 1.11. First, HG008 is now part of the training data. Second, we fixed how training labels are assigned at sites that carry more than one alternate allele: previously, when a somatic allele shared a site with a germline allele, the candidate could be matched to the wrong truth record and mislabeled. With both changes, DeepSomatic 1.11 recovers 46% of these indels with Illumina and 56% with PacBio on held-out chr1, up from 2 to 3% (**Figure 4**). ONT improves from 1% to 9% and remains the hardest case. Recall on HCC1395 is unchanged, because its truth set has so few of these variants to find.

![Figure 4: Recall on somatic variants within 5 bp of a germline variant]({{ site.baseurl }}/assets/images/2026-12-01-deepsomatic-1-11-hg008/figure4-germline-overlap.png)

_**Figure 4: Recall on somatic variants within 5 bp of a germline variant:** tumor-normal calling at 100% tumor purity on held-out chr1, for HG008 (top) and HCC1395 (bottom). The HCC1395 truth set has only 70 such SNVs and 4 such indels on chr1._

## Expanding Purity Training Data

Tumor purity is reflected in a sequencing dataset as the proportion of reads derived from tumor cells, after accounting for copy-number variation. DeepSomatic training data is derived from immortalized cell lines (HCC1395, HG008, etc.). As a result, the "purity" of these samples is 100%. Real tumor samples rarely exhibit 100% tumor purity. Instead, bulk tumor specimens frequently contain substantial non-malignant stromal and immune admixture, with median in silico purity estimates commonly clustering around 40-65% depending on the estimation method ([Haider et al., 2020](https://doi.org/10.1200/PO.20.00016)).

To better recapitulate real tumor samples, we simulated lower-purity training datasets. We generated synthetic datasets by mixing normal reads into our tumor read datasets to achieve desired purity levels (12.5%, 25%, 50%, and 75%). Our evaluations on held-out chr1 show improved performance at lower purity levels (**Figure 5**), particularly for indel variants. This comes with a small tradeoff at 100% purity, where tumor-normal SNV F1 is 0.1 to 0.4 points lower than DeepSomatic 1.10 and ONT indel F1 is 0.9 points lower. Because the model is tuned to call reliably across purities, 100% purity recall actually improves on every platform (by 0.9 to 1.3 points for SNVs and 4.0 to 9.2 points for indels), but the added sensitivity to low-VAF support lowers unfiltered precision by emitting more low-confidence calls; see [Filtering and Parameter Settings](#filtering-and-parameter-settings) for how to filter on `FORMAT/GQ` when higher precision is preferred.

![Figure 5: Performance across tumor purity]({{ site.baseurl }}/assets/images/2026-12-01-deepsomatic-1-11-hg008/figure5-purity-curves.png)

_**Figure 5: Performance across tumor purity:** tumor-normal F1 on held-out chr1 for HCC1395 (top) and HG008 (bottom), for SNVs (left) and indels (right). Solid lines are DeepSomatic 1.11 and dashed lines are DeepSomatic 1.10, colored by sequencing platform._

## Improved Panel of Normals

A Panel of Normals (PoN) is used to subtract germline variants and technical sequencing artifacts from tumor-only datasets. We provide a single, germline-focused PoN to users for the DeepSomatic 1.11 release. This is in contrast to DeepSomatic 1.10, which used two separate PoNs for short and long reads. Users seeking to better account for technical artifacts should explore generating their own PoN.

Our updated PoN incorporates gnomAD v4.1, 1000 Genomes v3, and CoLoRSdb v1.1.0[^3], with four key updates:

* **Biallelic normalization (bug fix):** All multiallelic rows from gnomAD, 1000 Genomes, and CoLoRSdb are split into normalized biallelic records. Because DeepSomatic matches PoN entries by full allele key, 6.64M multiallelic rows in the DeepSomatic 1.10 PoNs could never match biallelic calls; splitting them restores PoN filtering at those sites.
* **Expanded allele frequency coverage:** Indels are included down to an allele frequency of `1e-3` from all three sources, and gnomAD SNVs down to `1e-5`.
* **ClinVar clinical allele exclusion:** We removed 21,637 alleles that ClinVar lists as somatic in origin, oncogenic, or pathogenic (including likely pathogenic, drug-response, and risk-factor variants, whether somatic or germline). ClinVar catalogs variants associated with diseases and drug responses, and removing these alleles means the PoN never filters them, while benign and uncertain ClinVar variants stay in the PoN.
* **Runtime AF threshold:** At the default threshold `--pon_min_af=1e-4`, the PoN filters 72.1M SNVs and 17.6M indels (**Figure 6**). The file also stores a further 207.8M rarer gnomAD SNVs that apply only if the threshold is lowered.

The PoN ships inside the DeepSomatic 1.11 Docker image, where tumor-only runs enable it with `--use_default_pon_filtering`, and is also available here:

```
gs://deepvariant/models/DeepSomatic/1.11.0/pons/PON_gnomad_1000g_CoLoRSdb.GRCh38.vcf.gz
```

![Figure 6: Panel of normals allele counts]({{ site.baseurl }}/assets/images/2026-12-01-deepsomatic-1-11-hg008/figure6-panel-of-normals.png)

_**Figure 6:** The updated DeepSomatic PoN nearly triples the number of indels filtered by default, from about 6 million to 17.6 million._

The improved PoN raises tumor-only SNV F1 across every platform and indel F1 on HCC1395 by removing false positives (**Figure 7**). Tumor-only indel calling remains challenging in HG008, where the denser PoN removes most false positives but also filters some homopolymer somatic indels that match population alleles (lowering PacBio indel recall at 50% purity).

![Figure 7: Tumor-only F1 with DeepSomatic 1.10 vs 1.11 PoN]({{ site.baseurl }}/assets/images/2026-12-01-deepsomatic-1-11-hg008/figure7-pon-comparison.png)

_**Figure 7: Tumor-only F1:** On held-out chr1 at 50% tumor purity for HCC1395 and HG008, with the DeepSomatic 1.10 PoNs and with the DeepSomatic 1.11 PoN. The same DeepSomatic 1.11 models are used for both, so the difference is due to the PoN alone._

## Minor Changes

* Previously we removed regions with loss of heterozygosity (LoH) identified in the normal HCC1395 cell line. We identified additional LoH regions in our normal CASTLE cell lines and removed them from our training and analysis BED files.
* We now perform phasing by identifying haplotypes in the normal sample and assigning reads in the tumor sample based on observed haplotypes from the normal. This improves consistency between the normal and tumor samples in each model input, and improves phasing accuracy in LoH and copy-number-altered regions.
* New flag `--pon_min_af`: the minimum allele frequency a PoN record needs to filter a matching call (default `1e-4`). Lower it, for example to `1e-5`, for stricter germline filtering, or set it to `0` to filter every variant in the PoN.
* New flag `--somatic_min_prob_ratio`: by default, a site is filtered as `GERMLINE` whenever the model finds germline more likely than somatic. With this flag, such a site is called somatic if `P(somatic) / (P(germline) + P(somatic))` is at least the given value. It is unset by default. See [Filtering and Parameter Settings](#filtering-and-parameter-settings) below for usage guidance.
* We modified training to filter large indels beyond the sizes observed in our training datasets (many large indel events are unlabeled in SEQC2 + CASTLE datasets). This improves accuracy when calling large indel variants.

**Note:** We did not retrain WES or FFPE models for this release. However, for tumor-only models you may observe improved accuracy due to PoN improvements.

## Filtering and Parameter Settings {#filtering-and-parameter-settings}

DeepSomatic reports every call it classifies as somatic, without a confidence cutoff. Two adjustments can improve results on a given dataset.

* **Filtering `FORMAT/GQ`**: For higher precision, filter `PASS` calls on `FORMAT/GQ`, which is the confidence in the somatic call; this costs some recall, and the best cutoff varies by platform and by tumor-normal vs. tumor-only. For example, on Hs578T, filtering at `FORMAT/GQ >= 10` lifts 100% purity tumor-normal precision but lowers F1 at 12.5% to 25% purity and on Illumina (WGS) tumor-only indels.
* **`--somatic_min_prob_ratio`**: For tumor-only models, you can set `--somatic_min_prob_ratio` (around `0.2` is a reasonable starting point) to achieve higher recall on high-purity samples (80%+). Leave it unset unless purity is known to be high, as it reduces accuracy on lower-purity samples.

For example, to filter a DeepSomatic VCF to `PASS` calls with `FORMAT/GQ >= 10` using `bcftools`:

```bash
bcftools view -f PASS -i 'FORMAT/GQ>=10' -Oz -o filtered.vcf.gz input.vcf.gz
```

## Conclusion

HG008 lets us train and test DeepSomatic on somatic variants that were hard to benchmark before, in long repeats and on top of germline variants. DeepSomatic 1.11 calls many more of these, and it is more accurate on tumor-only and lower-purity samples. We encourage users to benchmark the updated models on their own data before applying them, and we welcome feedback, as it is critical for us to improve DeepSomatic.

We will continue to build on these improvements as new DSA-based benchmarking datasets become available, and we will experiment with novel strategies to further improve DeepSomatic accuracy.

DeepSomatic 1.11 is available on [GitHub](https://github.com/google/deepsomatic) and as a Docker image (`google/deepsomatic:1.11.0`).

---

[^1]: For historical reasons, we often refer to the Illumina whole-genome sequencing model as simply "WGS".
[^2]: [CASTLE: long-read sequencing panel of cancer cell lines to improve standards of somatic variant calling and benchmarking](https://aacrjournals.org/cancerres/article/86/7_Supplement/1510/781028/Abstract-1510-CASTLE-long-read-sequencing-panel-of). Cell lines included in the panel: HCC1954, HCC1937, H1437, H2009, Hs578T, and HCC1395.
[^3]: **PoN Dataset Attributions and Licenses:** The bundled GRCh38 PoN incorporates population allele frequencies from gnomAD v4.1 Genomes ([Chen et al., 2024](https://doi.org/10.1038/s41586-023-06045-0); [gnomad.broadinstitute.org](https://gnomad.broadinstitute.org); CC0 Public Domain Dedication), CoLoRSdb v1.1.0 ([Consortium of Long Read Sequencing, 2024](https://doi.org/10.5281/zenodo.11582689); [colorsdb.org](https://colorsdb.org); CC-BY 4.0, modified by filtering to allele frequency >= 0.001, splitting multi-allelic rows into biallelic records, and excluding ClinVar clinical alleles), and the 1000 Genomes Project v3 NYGC 30x cohort ([Byrska-Bishop et al., 2022](https://doi.org/10.1016/j.cell.2022.08.004); DeepVariant+GLnexus callset by [N.-C. Chen et al., 2023](https://doi.org/10.1186/s12859-023-05294-0); IGSR open access), with somatic, oncogenic, and pathogenic alleles excluded using NCBI ClinVar ([Landrum et al., 2018](https://pubmed.ncbi.nlm.nih.gov/29165669/); [ncbi.nlm.nih.gov/clinvar](https://www.ncbi.nlm.nih.gov/clinvar/); US federal public domain; for research use only and not intended for direct diagnostic use or medical decision-making).
