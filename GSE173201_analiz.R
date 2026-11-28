# 1. Read gene counts and the sample sheet from the repository root.
sayimlar <- read.csv("GSE173201_DESEQ2_raw_counts.csv.gz", check.names = FALSE)
ornek_bilgisi <- read.csv("ornek_bilgisi.csv")
stopifnot(all(ornek_bilgisi$ornek %in% names(sayimlar)),
          !anyDuplicated(sayimlar[[1]]), !anyDuplicated(ornek_bilgisi$ornek))
sayim_matrisi <- as.matrix(sayimlar[, ornek_bilgisi$ornek, drop = FALSE])
rownames(sayim_matrisi) <- sayimlar[[1]]

# 2. Set the reference cell line and treatment before fitting the interaction.
rownames(ornek_bilgisi) <- ornek_bilgisi$ornek
ornek_bilgisi$hucre_hatti <- factor(ornek_bilgisi$hucre_hatti, levels = c("A2780", "A2780cis"))
ornek_bilgisi$tedavi <- factor(ornek_bilgisi$tedavi, levels = c("kontrol", "sisplatin"))
stopifnot(identical(colnames(sayim_matrisi), rownames(ornek_bilgisi)),
          !anyNA(ornek_bilgisi), all(table(ornek_bilgisi$hucre_hatti, ornek_bilgisi$tedavi) == 3))

# 3. Hücre hattı, tedavi ve etkileşim etkilerini modelle

dds <- DESeq2::DESeqDataSetFromMatrix(
  countData = sayim_matrisi,
  colData = ornek_bilgisi,
  design = ~ hucre_hatti + tedavi + hucre_hatti:tedavi
)

dds <- DESeq2::DESeq(dds)
DESeq2::resultsNames(dds)
# 4. Araştırma sorusu için dört karşılaştırmayı çıkar

ilac <- "tedavi_sisplatin_vs_kontrol"
etkilesim <- "hucre_hattiA2780cis.tedavisisplatin"

# Kontrol koşulunda A2780cis / A2780
sonuc_kontrol <- DESeq2::results(dds, name = "hucre_hatti_A2780cis_vs_A2780")

# Her hücre hattında sisplatin / kendi kontrolü
yanit_A2780 <- DESeq2::results(dds, name = ilac)
yanit_A2780cis <- DESeq2::results(dds, contrast = list(c(ilac, etkilesim)))

# Sisplatin yanıtı iki hücre hattı arasında farklı mı?
sonuc_etkilesim <- DESeq2::results(dds, name = etkilesim)

# Kontrol koşulundaki TERT bulgusunu doğrula
tert_id <- "ENSG00000164362"
as.data.frame(sonuc_kontrol[tert_id, c("log2FoldChange", "padj")])
# 5. TERT ve CTCF sonuçlarını daha önce kaydedilen tabloyla doğrula

hedef_satirlar <- sayimlar$gene_name %in% c("CTCF", "TERT")
hedef_id <- sayimlar[[1]][hedef_satirlar]

karsilastirmalar <- list(
  "Kontrol: A2780cis / A2780" = sonuc_kontrol,
  "A2780: sisplatin / kontrol" = yanit_A2780,
  "A2780cis: sisplatin / kontrol" = yanit_A2780cis,
  "Etkileşim: A2780cis ilaç yanıtı / A2780 ilaç yanıtı" = sonuc_etkilesim
)

sonuc_tablosu <- do.call(rbind, lapply(names(karsilastirmalar), function(ad) {
  sonuc <- karsilastirmalar[[ad]][hedef_id, ]
  data.frame(
    gen = sayimlar$gene_name[hedef_satirlar],
    ensembl_id = hedef_id,
    karsilastirma = ad,
    log2FoldChange = sonuc$log2FoldChange,
    lfcSE = sonuc$lfcSE,
    pvalue = sonuc$pvalue,
    padj = sonuc$padj
  )
}))

# İki gen ve dört karşılaştırma için sonuç tablosunu kaydet
write.csv2(
  sonuc_tablosu,
  "GSE173201_TERT_CTCF_sonuclar.csv",
  row.names = FALSE
)
 
  # 6. En değişken 500 genle PCA grafiğini oluştur ve kaydet
  
  vsd <- DESeq2::vst(dds, blind = FALSE)
  
  pca_grafigi <- DESeq2::plotPCA(
    vsd,
    intgroup = c("hucre_hatti", "tedavi"),
    ntop = 500
  )
  
  print(pca_grafigi)
  
  ggplot2::ggsave(
    "GSE173201_PCA.png",
    plot = pca_grafigi,
    width = 18, height = 10, units = "cm",
    dpi = 300, bg = "white"
  )
  # 7. TERT ve CTCF için normalize edilmiş sayım grafiklerini kaydet
  
  gen_kimlikleri <- c(TERT = "ENSG00000164362", CTCF = "ENSG00000102974")
  
  for (gen in names(gen_kimlikleri)) {
    veri <- DESeq2::plotCounts(
      dds,
      gene = gen_kimlikleri[[gen]],
      intgroup = c("hucre_hatti", "tedavi"),
      returnData = TRUE,
      pc = 0
    )
    
    grafik <- ggplot2::ggplot(veri, ggplot2::aes(x = tedavi, y = count)) +
      ggplot2::geom_point(
        position = ggplot2::position_jitter(width = 0.08, height = 0, seed = 1),
        size = 3
      ) +
      ggplot2::facet_wrap(~ hucre_hatti) +
      ggplot2::labs(x = NULL, y = paste("Normalize edilmiş", gen, "sayımı")) +
      ggplot2::theme_classic()
    
    ggplot2::ggsave(
      filename = paste0("GSE173201_", gen, ".png"),
      plot = grafik,
      width = 16, height = 10, units = "cm", dpi = 300, bg = "white"
    )
  }
  
  # 8. Analizde kullanılan R ve paket sürümlerini kaydet
  writeLines(capture.output(sessionInfo()), "GSE173201_oturum_bilgisi.txt")