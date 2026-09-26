# ══════════════════════════════════════════════════════════════════
# circos_cnv_5tracks.R (Versão Corrigida: Ajuste de Raio e Legendas)
# ══════════════════════════════════════════════════════════════════

library(circlize)

# ─── Paths ───────────────────────────────────────────────────────
BASE <- "."   # set to your results/ folder
RAW_FILE  <- file.path(BASE, "..", "processed", "combined_cnvs_classified_adjusted.tsv")
SEG_FILE  <- file.path(BASE, "cnv_recurrence_by_segmentid_exact__by_patient.tsv")
CYTO_FREQ <- file.path(BASE, "cnv_recurrence_by_cytoband.tsv")
BINS_FILE <- file.path(BASE, "cnv_recurrence_by_bins_1Mb.tsv")
CYTOBAND  <- file.path(BASE, "..", "processed", "cytoBand_hg38.tsv")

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
  sub <- raw[raw$chr==ch, ]; if (nrow(sub)==0) next
  # Ajustado: Filtrar segmentos fora do limite hg38 para não distorcer o eixo X do gráfico
  sub$Start <- pmin(sub$Start, clen)
  sub$End <- pmin(sub$End, clen)
  brk <- seq(0, ceiling(clen/BIN)*BIN, by=BIN)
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
cf$lvl <- classify(cf$CNV_Type_Ajustado); cf$lvl <- cf[!is.na(cf$lvl), ]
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
  pos <- bp_pos$pos[bp_pos$chr==ch]
  pos <- pos[!is.na(pos)]
  if (length(pos)==0) next
  # Seguro contra outliers, mas confinado ao clen oficial do hg38
  pos <- pmin(pos, clen)
  brk <- seq(0, ceiling(clen/BIN)*BIN, by=BIN)
  h <- hist(pos, breaks=brk, plot=FALSE, include.lowest=TRUE)
  f5 <- rbind(f5, data.frame(chr=ch, start=brk[-length(brk)], end=brk[-1], n=h$counts))
}
f5$norm <- log1p(f5$n)/max(log1p(f5$n))

# ─── Helper: state track (position=state, color=frequency) ───────
LV <- list(
  xm2 = c(0.00, 0.20),   # 0 copies
  xm1 = c(0.20, 0.40),   # 1 copy
  x1  = c(0.60, 0.80),   # 3 copies
  x2  = c(0.80, 1.00))   # >=4 copies

draw_state <- function(df, th) {
  circos.genomicTrack(df[,c("chr","start","end","x2","x1","xm1","xm2")],
                      ylim=c(0,1), track.height=th, bg.col="#E5E7EB", bg.border="#CCC", bg.lwd=0.3,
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
                        circos.lines(CELL_META$cell.xlim, c(0.5,0.5), col="#444", lwd=0.4)