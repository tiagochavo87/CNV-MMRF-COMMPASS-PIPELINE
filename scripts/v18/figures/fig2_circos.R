# ══════════════════════════════════════════════════════════════════
# fig2_circos.R (originally circos_cnv_5tracks.R)
#
# Figure 2: genome-wide CNV architecture in multiple myeloma (MMRF CoMMpass, N=908)
#
# Inputs:  V18 results (cnv_recurrence_by_segmentid_exact__by_patient.tsv, cnv_recurrence_by_cytoband.tsv,
#          cnv_recurrence_by_bins_1Mb.tsv), V18 classified segment table, 03_dados_processados/cytoBand_hg38.tsv
#          (paths under COMMPASS_ROOT; see scripts/v18/README.md)
# Output:  Fig2_circos_V20.png (path set in the png() call)
# Usage:   Rscript fig2_circos.R
#
# LOGIC: each CNV track encodes COPY-NUMBER STATE by RADIAL POSITION,
#        and PATIENT FREQUENCY by COLOR INTENSITY.
#
#   Radial position within a track (bottom -> top):
#     0.00-0.20  Homozygous deletion (0 copies)   red scale
#     0.20-0.40  Loss (1 copy)                     red scale
#     0.50       Neutral (2 copies)  = center line
#     0.60-0.80  Gain (3 copies)                   blue scale
#     0.80-1.00  Amplification (>=4 copies)        blue scale
#
#   Color intensity = fraction of patients with that event in the bin
#     (light = few patients, dark = many patients)
#
# Structure (outer -> inner):
#   Ideogram (hg38, G-banding, wide) > T1 Raw > T2 Segment-exact
#   > T3 Cytoband > T4 1Mb bins > T5 Breakpoint density heatmap (narrow)
#
# Requirements: install.packages("circlize")
# ══════════════════════════════════════════════════════════════════

library(circlize)

# ─── Paths ───────────────────────────────────────────────────────
BASE <- file.path(Sys.getenv("COMMPASS_ROOT", "."), "V18_uma_amostra_por_paciente/05_resultados_pipeline/results")
RAW_FILE  <- file.path(Sys.getenv("COMMPASS_ROOT", "."), "V18_uma_amostra_por_paciente/01_entrada/combined_cnvs_classified_adjusted_uma_amostra.tsv")
SEG_FILE  <- file.path(BASE, "cnv_recurrence_by_segmentid_exact__by_patient.tsv")
CYTO_FREQ <- file.path(BASE, "cnv_recurrence_by_cytoband.tsv")
BINS_FILE <- file.path(BASE, "cnv_recurrence_by_bins_1Mb.tsv")
CYTOBAND  <- file.path(Sys.getenv("COMMPASS_ROOT", "."), "03_dados_processados/cytoBand_hg38.tsv")

N_PAT <- 908
chr_order <- paste0("chr", c(1:22, "X", "Y"))
BIN <- 1e6

# Copy-level classifier
classify <- function(t) {
  ifelse(grepl("High-level|>=4|\u22654", t), "x2",
  ifelse(grepl("Gain", t), "x1",
  ifelse(grepl("Loss \\(1", t), "xm1",
  ifelse(grepl("Homozygous", t), "xm2", NA))))
}

# Color scales (intensity = frequency)
blue_fun <- colorRamp2(c(0, 0.5, 1), c("#DEEBF7", "#2171B5", "#08306B"))
red_fun  <- colorRamp2(c(0, 0.5, 1), c("#FEE0D2", "#CB181D", "#67000D"))
ylor_fun <- colorRamp2(c(0, 0.5, 1), c("#F0F0F0", "#737373", "#000000"))  # grayscale

ci <- read.chromInfo(species="hg38")$df
ci <- ci[ci$chr %in% chr_order, ]

# ─── T1: raw, unique patients per level per 1 Mb bin ─────────────
cat("T1 raw...\n")
raw <- read.delim(RAW_FILE, stringsAsFactors=FALSE)
raw$chr <- paste0("chr", raw$Chromosome)
raw <- raw[raw$chr %in% chr_order, ]
raw$lvl <- classify(raw$CNV_Type_Ajustado)
raw <- raw[!is.na(raw$lvl), ]

f1 <- data.frame()
for (ch in chr_order) {
  clen <- ci$end[ci$chr==ch]; if (length(clen)==0) next
  brk <- seq(0, clen, by=BIN)
  sub <- raw[raw$chr==ch, ]; if (nrow(sub)==0) next
  for (j in 1:(length(brk)-1)) {
    bs <- brk[j]; be <- brk[j+1]
    ov <- sub[sub$Start < be & sub$End > bs, ]
    cnt <- function(L) length(unique(ov$Participant_ID[ov$lvl==L]))
    f1 <- rbind(f1, data.frame(chr=ch, start=bs, end=be,
      x2=cnt("x2")/N_PAT, x1=cnt("x1")/N_PAT,
      xm1=cnt("xm1")/N_PAT, xm2=cnt("xm2")/N_PAT))
  }
}

# ─── T4: 1 Mb bins recurrence ────────────────────────────────────
cat("T4 bins...\n")
bn <- read.delim(BINS_FILE, stringsAsFactors=FALSE)
bn$chr <- paste0("chr", bn$Chromosome); bn <- bn[bn$chr %in% chr_order, ]
bn$lvl <- classify(bn$CNV_Type_Ajustado); bn <- bn[!is.na(bn$lvl), ]
bn$freq <- bn$n_patients/N_PAT
f4 <- reshape(bn[,c("chr","BinStart","BinEnd","lvl","freq")],
  idvar=c("chr","BinStart","BinEnd"), timevar="lvl", direction="wide")
names(f4) <- sub("freq\\.","",names(f4))
for (k in c("x2","x1","xm1","xm2")) if (!k %in% names(f4)) f4[[k]] <- 0
f4[is.na(f4)] <- 0; names(f4)[2:3] <- c("start","end")

# ─── T3: cytoband recurrence ─────────────────────────────────────
cat("T3 cytoband...\n")
cf <- read.delim(CYTO_FREQ, stringsAsFactors=FALSE)
cbd <- read.delim(CYTOBAND, stringsAsFactors=FALSE)
cbd$Chromosome <- gsub("chr","",cbd$Chromosome)
cf$Chromosome <- as.character(cf$Chromosome)
cf$lvl <- classify(cf$CNV_Type_Ajustado); cf <- cf[!is.na(cf$lvl), ]
cf$freq <- cf$n_patients/N_PAT
cfm <- merge(cf, cbd[,c("Chromosome","Start","End","Cytoband")],
             by=c("Chromosome","Cytoband"))
cfm$chr <- paste0("chr", cfm$Chromosome); cfm <- cfm[cfm$chr %in% chr_order, ]
f3 <- reshape(cfm[,c("chr","Start","End","lvl","freq")],
  idvar=c("chr","Start","End"), timevar="lvl", direction="wide")
names(f3) <- sub("freq\\.","",names(f3))
for (k in c("x2","x1","xm1","xm2")) if (!k %in% names(f3)) f3[[k]] <- 0
f3[is.na(f3)] <- 0; names(f3)[2:3] <- c("start","end")

# ─── T2: segment-exact recurrence (>=5 patients) ─────────────────
cat("T2 segment-exact...\n")
seg <- read.delim(SEG_FILE, stringsAsFactors=FALSE)
seg$lvl <- classify(seg$CNV_Type_Ajustado)
seg <- seg[!is.na(seg$lvl) & seg$n_patients>=5, ]
pp <- do.call(rbind, strsplit(seg$SegmentID_exact, "[:-]"))
seg$chr <- paste0("chr", pp[,1])
seg$start <- as.numeric(pp[,2]); seg$end <- as.numeric(pp[,3])
seg <- seg[seg$chr %in% chr_order, ]
seg$freq <- seg$n_patients/N_PAT
f2w <- reshape(seg[,c("chr","start","end","lvl","freq")],
  idvar=c("chr","start","end"), timevar="lvl", direction="wide")
names(f2w) <- sub("freq\\.","",names(f2w))
for (k in c("x2","x1","xm1","xm2")) if (!k %in% names(f2w)) f2w[[k]] <- 0
f2w[is.na(f2w)] <- 0

# ─── T5: breakpoint density heatmap ──────────────────────────────
cat("T5 breakpoint heatmap...\n")
bp_pos <- data.frame(chr=c(raw$chr, raw$chr), pos=c(raw$Start, raw$End))
bp_pos <- bp_pos[bp_pos$chr %in% chr_order, ]
f5 <- data.frame()
for (ch in chr_order) {
  clen <- ci$end[ci$chr==ch]; if (length(clen)==0) next
  brk <- unique(c(seq(0, clen, by=BIN), clen)); pp <- pmin(pmax(bp_pos$pos[bp_pos$chr==ch],0),clen)
  h <- hist(pp, breaks=brk, plot=FALSE)
  f5 <- rbind(f5, data.frame(chr=ch, start=brk[-length(brk)], end=brk[-1], n=h$counts))
}
f5$norm <- log1p(f5$n)/max(log1p(f5$n))

# ─── Helper: state track (position=state, color=frequency) ───────
# Sub-band fractions within the track height
LV <- list(
  xm2 = c(0.00, 0.20),   # 0 copies
  xm1 = c(0.20, 0.40),   # 1 copy
  x1  = c(0.60, 0.80),   # 3 copies
  x2  = c(0.80, 1.00))   # >=4 copies
draw_state <- function(df, th) {
  circos.genomicTrack(df[,c("chr","start","end","x2","x1","xm1","xm2")],
    ylim=c(0,1), track.height=th, bg.col="#EDEDED", bg.border="#CCC", bg.lwd=0.3,
    panel.fun=function(region, value, ...) {
      for (i in seq_len(nrow(region))) {
        for (lv in names(LV)) {
          f <- value[[lv]][i]
          if (!is.na(f) && f > 0.02) {
            cc <- if (lv %in% c("x1","x2")) blue_fun(min(f,1)) else red_fun(min(f,1))
            circos.rect(region$start[i], LV[[lv]][1], region$end[i], LV[[lv]][2],
                        col=cc, border=NA)
          }
        }
      }
      circos.lines(CELL_META$cell.xlim, c(0.5,0.5), col="#444", lwd=0.4)  # 2-copy line
    })
}

# ─── Plot ────────────────────────────────────────────────────────
cat("Rendering...\n")
png(file.path(Sys.getenv("COMMPASS_ROOT", "."), "V20_BMCBioinf/auditoria/figuras_novas/Fig2_circos_V20.png"), width=4200, height=4500, res=330)
circos.clear()
circos.par("gap.degree"=1.5, "start.degree"=90, "cell.padding"=c(0,0,0,0), "canvas.xlim"=c(-1.05,1.05), "canvas.ylim"=c(-1.20,1.02))
circos.initializeWithIdeogram(species="hg38", chromosome.index=chr_order,
  plotType=c("ideogram","labels"), ideogram.height=0.07)   # wide ideogram

draw_state(f1,  0.12)   # T1 raw
draw_state(f2w, 0.12)   # T2 segment-exact
draw_state(f3,  0.12)   # T3 cytoband
draw_state(f4,  0.12)   # T4 1Mb bins

# T5 narrow breakpoint heatmap (grayscale) — extra gap before it
circos.par("track.margin" = c(0.015, 0.005))  # bottom, top margin (more space above T5)
circos.genomicTrack(f5[,c("chr","start","end","norm")],
  ylim=c(0,1), track.height=0.05, bg.border="#CCC", bg.lwd=0.3,
  panel.fun=function(region, value, ...) {
    for (i in seq_len(nrow(region)))
      circos.rect(region$start[i], 0, region$end[i], 1,
                  col=ylor_fun(value[i,1]), border=NA)
  })

# (track labels removed — they overlapped the data)

# ── Central legend: track descriptions (manuscript terminology) ──
text(0, 0.10, paste(
  "Outer \u2192 Inner",
  "Ideogram: hg38 (G-banding)",
  "Track 1 \u2014 Raw CNV segments",
  "Track 2 \u2014 Exact intervals (SegmentID_exact)",
  "Track 3 \u2014 Cytobands (hg38)",
  "Track 4 \u2014 1 Mb bins",
  "Track 5 \u2014 Breakpoint density", sep="\n"),
  cex=0.62, font=2, col="#111")

# ── Three colorbars in the center (manual gradient bars) ─────────
draw_cbar <- function(x0, x1, y, label, colfun) {
  nseg <- 50
  xs <- seq(x0, x1, length.out=nseg+1)
  for (i in 1:nseg) {
    rect(xs[i], y, xs[i+1], y+0.018,
         col=colfun((i-0.5)/nseg), border=NA)
  }
  text((x0+x1)/2, y-0.025, label, cex=0.42, col="#333", font=2)
}
draw_cbar(-0.21, -0.03, -0.09, "Gain / Amp freq.", blue_fun)
draw_cbar( 0.03,  0.21, -0.09, "Loss / Del freq.", red_fun)
draw_cbar(-0.115, 0.115, -0.19, "Breakpoints / 1 Mb", ylor_fun)

# Bottom legend: copy-number states (title back at the bottom)
legend(x=0, y=-1.03, xjust=0.5, yjust=1, ncol=3, bty="n", cex=0.88, text.font=2,
  title="Copy-number state by radial position \u00b7 color intensity = patient frequency",
  legend=c("Amplification (>=4 copies)","Gain (3 copies)",
           "Neutral (2 copies) center","Loss (1 copy)",
           "Homozygous deletion (0 copies)","Breakpoint density (grayscale)"),
  fill=c("#08306B","#2171B5","#999999","#CB181D","#67000D", "#737373"),
  border=NA)

circos.clear()
dev.off()
cat("Saved: circos_cnv_5tracks.png\n")
