# c2_label_editor.R  Interactive page to place the peak labels of the C2-only manhattan by hand (free dragging).
# Shows each lineage's C2 track (max per 250 kb bin, for context) with the triangles; labels can be dragged anywhere;
# "Copy positions" gives a TSV (lineage, peak, x_mb, y_rel = height / that lineage's C2 max) to paste into
# baypass/<set>/files/c2only/c2_label_positions.tsv, which c2_panel.R then uses instead of its automatic layout.
# Inputs:  baypass/<set>/files/baypass_snps.tsv.gz ; files/c2only/{c2_peaks,c2_p90_excursions,c2_peak_curation}.tsv
# Outputs: baypass/<set>/c2only_label_editor.html
# Run from the repo root: Rscript 05_selection/scans/baypass/shared_scripts/c2_label_editor.R

suppressPackageStartupMessages(library(jsonlite))
source("05_selection/scans/baypass/shared_scripts/bp_sets.R")
# Variant (as c2_panel.R): OT_C2_OUT = output root, OT_C2_EXTRA (+ OT_C2_BP, OT_C2_EXTRA_LAB) = the statistics to place
# labels for, instead of the two canonical C2 lineages; OT_C2_RUN names the page (c2only_label_editor_<run>.html)
set <- Sys.getenv("OT_C2_SET", "demes9"); OUT <- Sys.getenv("OT_C2_OUT", ""); run <- Sys.getenv("OT_C2_RUN", "")
F <- if (nzchar(OUT)) file.path(OUT, "files/c2only") else bp_dir(set, "files/c2only")
ext <- strsplit(Sys.getenv("OT_C2_EXTRA", ""), ",")[[1]]
bp <- read.delim(gzfile(if (length(ext)) Sys.getenv("OT_C2_BP") else bp_dir(set, "files/baypass_snps.tsv.gz")), colClasses = c(CHROM = "character"))
bp <- bp[!(bp$comp == "chr5" & bp$omega == "chr5"), ]
chroms <- unique(bp$CHROM); len <- tapply(bp$POS, bp$CHROM, max)[chroms]
off <- c(0, cumsum(len[-length(len)] + 2e6)); names(off) <- chroms
gx <- function(chr, x) unname((off[chr] + x) / 1e6)
lin <- if (length(ext)) setNames(ext, ext) else c(Australia = "aus_vs_italy", `North America` = "usa_vs_aus")
lab <- strsplit(Sys.getenv("OT_C2_EXTRA_LAB", ""), ",")[[1]]; lin_name <- if (length(ext) && length(lab) == length(ext)) setNames(lab, ext) else setNames(names(lin), names(lin))
pk <- read.delim(file.path(F, "c2_peaks.tsv"), colClasses = c(chr = "character")); pk <- pk[!is.na(pk$peak) & pk$set != "stack only" & pk$lineage %in% names(lin), ]
y9 <- read.delim(file.path(F, "c2_p90_excursions.tsv"), colClasses = c(chr = "character")); y9 <- y9[y9$lineage %in% names(lin), ]
cf <- file.path(F, "c2_peak_curation.tsv")
cur <- if (file.exists(cf)) read.delim(cf, stringsAsFactors = FALSE, fileEncoding = "UTF-8") else data.frame(auto_id = character(0), peak = character(0), cherry_labels = character(0))
tri <- rbind(data.frame(lineage = pk$lineage, auto = pk$peak, x = gx(pk$chr, (pk$start + pk$end) / 2),
                        tier = ifelse(pk$set == "canonical (local score 99 %)", "99", "95")),
             data.frame(lineage = y9$lineage, auto = y9$peak, x = gx(y9$chr, y9$pos), tier = rep("90", nrow(y9))))
i <- match(tri$auto, cur$auto_id); tri$peak <- ifelse(is.na(i), tri$auto, cur$peak[i])
tri$label <- ifelse(is.na(i), tri$auto, ifelse(is.na(cur$cherry_labels[i]) | cur$cherry_labels[i] == "", cur$peak[i], paste0(cur$peak[i], "\n", cur$cherry_labels[i])))
# OT_C2_LABEL_TABLE = the labels exactly as c2_panel.R draws them (files/c2only/c2_label_table<sfx>.tsv: with the gene
# line, so their real width is what gets placed)
ltf <- Sys.getenv("OT_C2_LABEL_TABLE", "")
if (nzchar(ltf)) { tri <- read.delim(ltf, stringsAsFactors = FALSE, fileEncoding = "UTF-8"); tri$label <- gsub("\\n", "\n", tri$label, fixed = TRUE) }
dat <- lapply(names(lin), function(L) {
  y <- bp[[paste0("C2_", lin[[L]])]]; ok <- !is.na(y); x <- gx(bp$CHROM[ok], bp$POS[ok]); y <- y[ok]
  b <- floor(x / 0.25); m <- tapply(seq_along(y), b, function(j) j[which.max(y[j])])
  list(lineage = L, name = lin_name[[L]], ymax = max(y), px = round(x[m], 2), py = round(y[m], 2), band = match(bp$CHROM[ok][m], chroms) %% 2,
       tri = tri[tri$lineage == L, c("peak", "x", "tier", "label")]) })
chr <- data.frame(chr = chroms, mid = gx(chroms, len / 2))
# previous hand positions, if any, are the starting point
pf <- file.path(F, "c2_label_positions.tsv"); prev <- if (file.exists(pf)) read.delim(pf) else list()   # list() -> JSON [] (NULL gives {} and breaks .find)
J <- toJSON(list(lin = dat, chr = chr, xmax = max(gx(chroms, len)), prev = prev), auto_unbox = TRUE, dataframe = "rows")

html <- paste0('<!doctype html><html lang="en"><head><meta charset="utf-8"><title>C2 label editor</title>
<style>body{font-family:Arial,sans-serif;margin:12px;background:#fff;color:#222}svg{border:1px solid #ccc;background:#fff}
.lab{cursor:move;font-size:20px;line-height:0.85;user-select:none}.lab:hover{font-weight:bold}button{margin:6px 6px 6px 0;padding:6px 10px}
textarea{width:100%;height:140px;font-family:monospace;font-size:12px}</style></head><body>
<b>Drag the labels.</b> Lines follow. Then "Copy positions" and paste the table to Claude (or save as c2_label_positions.tsv).
<div><button onclick="copyPos()">Copy positions</button><button onclick="reset()">Reset to automatic</button></div>
<svg id="s" width="1400" height="760"></svg><textarea id="out" readonly></textarea>
<script>const D=', J, ';
const W=1400,ML=60,MR=20,PH=300,GAP=60,TOP=30,col={"99":"#C00000","95":"#E07000","90":"#E8B800"};
const svg=document.getElementById("s"),NS="http://www.w3.org/2000/svg";
const X=x=>ML+(W-ML-MR)*x/D.xmax, Xi=p=>(p-ML)*D.xmax/(W-ML-MR);
function el(t,a,p){const e=document.createElementNS(NS,t);for(const k in a)e.setAttribute(k,a[k]);(p||svg).appendChild(e);return e}
const labs=[];
D.lin.forEach((L,k)=>{const y0=TOP+k*(PH+GAP), top=L.ymax*1.9, Y=v=>y0+PH-PH*v/top, Yi=p=>(y0+PH-p)*top/PH;
 el("rect",{x:ML,y:y0,width:W-ML-MR,height:PH,fill:"none",stroke:"#999"});
 el("text",{x:ML+5,y:y0+15,"font-size":13,"font-weight":"bold"}).textContent=L.name;
 L.px.forEach((x,j)=>el("circle",{cx:X(x),cy:Y(L.py[j]),r:1.6,fill:L.band[j]?"#555":"#999"}));
 D.chr.forEach(c=>el("text",{x:X(c.mid),y:y0+PH+14,"font-size":10,"text-anchor":"middle"}).textContent=c.chr);
 L.tri.forEach(t=>{const ty=Y(L.ymax*1.2), tx=X(t.x);
  el("polygon",{points:`${tx-6},${ty-10} ${tx+6},${ty-10} ${tx},${ty}`,fill:col[t.tier],stroke:"#000","stroke-width":0.5});
  const ln=el("line",{x1:tx,y1:ty-10,stroke:col[t.tier],"stroke-width":1});
  const g=el("text",{class:"lab",fill:col[t.tier],"text-anchor":"middle"});
  t.label.split("\\n").forEach((s,q)=>{const sp=el("tspan",{x:0,dy:q?"0.95em":"0"},g);sp.textContent=s});
  const o={L:L.lineage,peak:t.peak,g,ln,Y,Yi,auto:[tx,ty-40]};
  const p=(D.prev||[]).find(r=>r.lineage===L.lineage&&r.peak===t.peak);
  place(o,p?X(p.x_mb):tx,p?Y(p.y_rel*L.ymax):ty-40);labs.push(o)})});
function place(o,x,y){o.x=x;o.y=y;o.g.setAttribute("transform",`translate(${x},${y})`);
 o.g.querySelectorAll("tspan").forEach(s=>s.setAttribute("x",0));const b=o.g.getBBox();
 o.ln.setAttribute("x2",x);o.ln.setAttribute("y2",y+b.y+b.height+2)}
let drag=null,dx=0,dy=0;
svg.addEventListener("pointerdown",e=>{const o=labs.find(l=>l.g.contains(e.target));if(!o)return;drag=o;
 const p=pt(e);dx=p.x-o.x;dy=p.y-o.y;svg.setPointerCapture(e.pointerId)});
svg.addEventListener("pointermove",e=>{if(!drag)return;const p=pt(e);place(drag,p.x-dx,p.y-dy)});
svg.addEventListener("pointerup",()=>{drag=null;copyPos(false)});
function pt(e){const r=svg.getBoundingClientRect();return{x:e.clientX-r.left,y:e.clientY-r.top}}
function reset(){labs.forEach(o=>place(o,o.auto[0],o.auto[1]));copyPos(false)}
function copyPos(clip=true){const ym=Object.fromEntries(D.lin.map(l=>[l.lineage,l.ymax]));
 const t="lineage\\tpeak\\tx_mb\\ty_rel\\n"+labs.map(o=>[o.L,o.peak,Xi(o.x).toFixed(2),(o.Yi(o.y)/ym[o.L]).toFixed(3)].join("\\t")).join("\\n");
 document.getElementById("out").value=t;if(clip&&navigator.clipboard)navigator.clipboard.writeText(t).catch(()=>{})}
copyPos(false);
</script></body></html>')
f_out <- if (nzchar(OUT)) file.path(OUT, paste0("c2only_label_editor", if (nzchar(run)) paste0("_", run), ".html")) else bp_dir(set, "c2only_label_editor.html"); writeLines(html, f_out, useBytes = TRUE); message("c2_label_editor.R -> ", f_out)
