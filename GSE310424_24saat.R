if (!requireNamespace("tximport", quietly = TRUE)) {
  BiocManager::install("tximport", ask = FALSE, update = FALSE)
}
library(tximport)
library(DESeq2)
library(ggplot2)

# 1. Klasörler ve deney tasarımı
klasor <- "GSE310424_24saat"
veri_klasoru <- file.path(klasor, "RSEM")
dir.create(veri_klasoru, recursive = TRUE, showWarnings = FALSE)

ornekler24 <- data.frame(
  ornek = c("V1", "V2", "V3", "C1", "C2", "C3"),
  gsm = paste0("GSM", 9300998:9301003),
  tedavi = factor(
    rep(c("Kontrol", "Sisplatin"), each = 3),
    levels = c("Kontrol", "Sisplatin")
  )
)
rownames(ornekler24) <- ornekler24$ornek
print(ornekler24)

# 2. Altı örneğin yalnızca gen düzeyindeki RSEM dosyalarını indir
dosya_adlari <- paste0(
  ornekler24$gsm, "_", ornekler24$ornek, "_rsem.genes.results.gz"
)
dosyalar24 <- file.path(veri_klasoru, dosya_adlari)
names(dosyalar24) <- ornekler24$ornek

geo_klasoru <- sub("[0-9]{3}$", "nnn", ornekler24$gsm)
adresler <- paste0(
  "https://ftp.ncbi.nlm.nih.gov/geo/samples/",
  geo_klasoru, "/", ornekler24$gsm, "/suppl/", dosya_adlari
)

options(timeout = max(600, getOption("timeout")))

for (i in seq_along(dosyalar24)) {
  hedef <- dosyalar24[[i]]
  if (!file.exists(hedef)) {
    gecici <- paste0(hedef, ".part")
    durum <- download.file(adresler[i], gecici, mode = "wb", method = "libcurl")
    stopifnot(durum == 0L, file.rename(gecici, hedef))
  }
}

# 3. RSEM tahminlerini ve etkin gen uzunluklarını içe aktar
txi24 <- tximport(
  dosyalar24,
  type = "rsem",
  txIn = FALSE,
  txOut = FALSE
)
stopifnot(identical(colnames(txi24$counts), rownames(ornekler24)))

# Sürüm eklerini yalnızca hedefleri ararken kaldır.
hedefler <- c(CTCF = "ENSG00000102974", TERT = "ENSG00000164362")
tam_id <- rownames(txi24$counts)
temel_id <- sub("\\.[0-9]+$", "", tam_id)
stopifnot(all(vapply(hedefler, function(id) sum(temel_id == id) == 1L,
                     logical(1))))

hedef_id24 <- tam_id[match(hedefler, temel_id)]
kontrol_sayimlari <- txi24$counts[hedef_id24, , drop = FALSE]
rownames(kontrol_sayimlari) <- names(hedefler)
print(round(kontrol_sayimlari, 2))

# 4. Model için geçerli genleri seç.
# Altı örnekte de sıfır olan genler karşılaştırmaya bilgi sağlamaz.
gecerli <- rowSums(txi24$counts) > 0 &
  rowSums(!is.finite(txi24$length) | txi24$length <= 0) == 0

stopifnot(all(hedef_id24 %in% tam_id[gecerli]))
for (alan in c("counts", "abundance", "length")) {
  txi24[[alan]] <- txi24[[alan]][gecerli, , drop = FALSE]
}

# 5. Sisplatin / DMF kontrolü karşılaştırması
dds24 <- DESeqDataSetFromTximport(
  txi24,
  colData = ornekler24,
  design = ~ tedavi
)
dds24 <- DESeq(dds24)

res24 <- results(
  dds24,
  contrast = c("tedavi", "Sisplatin", "Kontrol"),
  alpha = 0.05
)

hedef_sonuc24 <- data.frame(
  gen = names(hedefler),
  ensembl_id = hedef_id24,
  as.data.frame(res24[hedef_id24,
                      c("baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj")]),
  row.names = NULL
)
hedef_sonuc24$kat_degisim <- 2^hedef_sonuc24$log2FoldChange
hedef_sonuc24$yuzde_degisim <- 100 * (hedef_sonuc24$kat_degisim - 1)

write.csv2(hedef_sonuc24, file.path(klasor, "TERT_CTCF_24saat_sonuclar.csv"),
           row.names = FALSE)
write.csv2(ornekler24, file.path(klasor, "ornek_bilgisi.csv"), row.names = FALSE)

# 6. Her noktası bir biyolojik tekrarı gösteren hedef gen grafiği
norm24 <- counts(dds24, normalized = TRUE)[hedef_id24, , drop = FALSE]

grafik_verisi24 <- do.call(rbind, lapply(seq_along(hedefler), function(i) {
  data.frame(
    gen = names(hedefler)[i],
    ornek = colnames(norm24),
    tedavi = ornekler24[colnames(norm24), "tedavi"],
    sayim = as.numeric(norm24[i, ])
  )
}))

grafik24 <- ggplot(grafik_verisi24, aes(x = tedavi, y = sayim, colour = tedavi)) +
  geom_point(
    position = position_jitter(width = 0.07, height = 0, seed = 1),
    size = 3
  ) +
  facet_wrap(~ gen, scales = "free_y") +
  scale_colour_manual(values = c(Kontrol = "#2166AC", Sisplatin = "#B35806")) +
  labs(
    title = "A2780 hücrelerinde 24 saatlik sisplatin yanıtı",
    subtitle = "10 µM sisplatin ve DMF kontrolü, her grupta üç biyolojik tekrar",
    x = NULL, y = "Normalize edilmiş sayım"
  ) +
  theme_classic() +
  theme(legend.position = "none")

print(grafik24)
ggsave(file.path(klasor, "TERT_CTCF_24saat.png"), grafik24,
       width = 17, height = 10, units = "cm", dpi = 300, bg = "white")

# 7. Örneklerin genel benzerliğini PCA ile incele
vsd24 <- varianceStabilizingTransformation(dds24, blind = TRUE)
pca24_veri <- plotPCA(vsd24, intgroup = "tedavi", returnData = TRUE)
varyans24 <- round(100 * attr(pca24_veri, "percentVar"), 1)

pca24 <- ggplot(pca24_veri, aes(PC1, PC2, colour = tedavi, label = name)) +
  geom_point(size = 3) +
  geom_text(vjust = -0.8, show.legend = FALSE) +
  scale_colour_manual(values = c(Kontrol = "#2166AC", Sisplatin = "#B35806")) +
  labs(
    title = "GSE310424 örneklerinin PCA grafiği",
    x = paste0("PC1 (%", varyans24[1], ")"),
    y = paste0("PC2 (%", varyans24[2], ")"),
    colour = "Koşul"
  ) +
  theme_classic()

ggsave(file.path(klasor, "PCA_24saat.png"), pca24,
       width = 15, height = 10, units = "cm", dpi = 300, bg = "white")

writeLines(capture.output(sessionInfo()), file.path(klasor, "oturum_bilgisi.txt"))

# Console'da son olarak araştırma sorusunun cevabını göster
print(hedef_sonuc24[, c("gen", "log2FoldChange", "yuzde_degisim", "padj")],
      row.names = FALSE)