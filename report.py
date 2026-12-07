"""A self-contained aggregate explorer, usable from disk."""

import csv, json
from pathlib import Path

root = Path(__file__).resolve().parent
with (root / "results/curves.csv").open() as f:
    rows = [
        r
        for r in csv.DictReader(f)
        if r["cohort"]
        in [
            "All",
            "Whole",
            "RNA binding",
            "Protein binding",
            "Condensate scaffold",
            "FUS",
        ]
    ]
html = """<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>What a confidence filter leaves visible</title>
<style>
body{max-width:820px;margin:5vh auto;padding:0 5%;color:#153744;background:#faf9f4;font:17px/1.55 system-ui}h1{font:normal clamp(34px,5vw,56px)/1.08 Georgia;max-width:20em}header,small{color:#48666c}header{letter-spacing:.12em;font-size:13px}section{padding:5%;background:white;border:1px solid #dce4df;border-radius:18px}input{width:100%;accent-color:#00796f}label{display:block;margin:1em 0}select{font:inherit;max-width:100%}table{width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums}td,th{text-align:right;padding:12px 3px;vertical-align:top;border-bottom:1px solid #dde5e1}td:first-child,th:first-child{text-align:left}i{display:block;background:#087970;height:9px;margin:4px 0}b{font-size:1.4em}a{color:#07675f}@media(max-width:480px){table{font-size:14px}section{padding:4%}}
</style><header>HONGRUI LIU &nbsp; / &nbsp; STRUCTURE AND DISORDER</header>
<h1>What does a confidence filter leave visible?</h1>
<p>Move the cutoff to see how much of the annotated span remains. Each protein contributes equally. The first row uses the full chain of the same 440 proteins for context.</p>
<section><label for="cut">Minimum AlphaFold pLDDT &nbsp; <b id="value">70</b></label><input id="cut" type="range" min="0" max="95" step="5" value="70">
<div aria-live="polite"><table><thead><tr><th>Group</th><th>Mean retained</th><th>None retained</th></tr></thead><tbody id="rows"></tbody></table><p id="note"></p></div></section>
<h2>Why FUS changes the interpretation</h2><p>A broad annotation can cover hundreds of positions. At 70, FUS retains 120 of 507 positions where disorder and molecular function annotations overlap. Restrict the function records to spans of at most 50 residues and only 11 positions qualify, with none retained. The model stayed the same. The question changed.</p>
<p>Functional groups overlap. A position inside an annotated span need not be individually necessary for that function. Zero coverage means that no position passes this display rule. It says nothing about whether a protein works.</p>
<p><a href="https://github.com/rayliulhr/disorder-coverage-audit">Methods, paired controls and model checks</a> · DisProt 2026_06 · AlphaFold scores via MobiDB</p>
<script>const data=DATA,el=id=>document.getElementById(id),pct=x=>(100*x).toFixed(1)+'%';
function draw(){const t=el('cut').value;el('value').textContent=t;const group=data.filter(r=>r.threshold===t);group.unshift(group.pop());el('rows').innerHTML=group.map(r=>'<tr><td>'+({Whole:'Whole chain',All:'Annotated disorder'}[r.cohort]||r.cohort)+'<br><small>n = '+r.n+'</small></td><td>'+pct(r.mean)+'<i style="width:'+pct(r.mean)+'"></i></td><td>'+(r.n==='1'?(+r.zero?'Yes':'No'):pct(r.zero))+'</td></tr>').join('');const r=group[1];el('note').textContent='Annotated disorder, 95% cluster bootstrap interval '+pct(r.lo)+' to '+pct(r.hi)+'. Pooling positions instead gives '+pct(r.pooled)+'.'}
el('cut').oninput=draw;draw()</script></html>"""
(root / "explore.html").write_text(
    html.replace("DATA", json.dumps(rows, separators=(",", ":")))
)
