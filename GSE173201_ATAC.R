library(GenomicRanges)
library(rtracklayer)
library(ggplot2)

klasor <- "ATAC"

gruplar <- data.frame(
  gsm = c("GSM5261787", "GSM5261789", "GSM5261788", "GSM5261790"),
  hucre_hatti = c("A2780", "A2780", "A2780cis", "A2780cis"),
  tedavi = c("Kontrol", "Sisplatin", "Kontrol", "Sisplatin")
)

dosyalar <- list.files(klasor, full.names = TRUE)

dosya_bul <- function(gsm, uzanti) {
  adaylar <- dosyalar[
    startsWith(basename(dosyalar), gsm) &
      grepl(uzanti, basename(dosyalar), ignore.case = TRUE)
  ]
  if (length(adaylar) != 1) {
    stop(gsm, " için ", uzanti, " ile eşleşen dosya sayısı: ", length(adaylar))
  }
  adaylar
}

hedef_bas <- 1294951L
hedef_son <- 1294986L
pencere_bas <- hedef_bas - 1000L
pencere_son <- hedef_son + 1000L

sinyaller <- list()
ozetler <- list()

for (i in seq_len(nrow(gruplar))) {
  gsm <- gruplar$gsm[i]
  bw <- BigWigFile(dosya_bul(gsm, "\\.(bw|bigwig)$"))
  pik_dosyasi <- dosya_bul(gsm, "\\.narrowPeak(\\.gz)?$")
  
  # Bazı genom dosyalarında kromozom adı "chr5", bazılarında "5" yazılır.
  krom <- intersect(c("chr5", "5"), seqlevels(seqinfo(bw)))
  if (length(krom) != 1) stop(gsm, ": kromozom 5 bulunamadı.")
  
  pencere <- GRanges(krom, IRanges(pencere_bas, pencere_son))
  iz <- import(bw, which = pencere)
  
  # BigWig'de kayıt olmayan bazları NA olarak koru.
  konum <- seq.int(pencere_bas, pencere_son)
  sinyal <- rep(NA_real_, length(konum))
  
  for (j in seq_along(iz)) {
    ilk <- max(start(iz)[j], pencere_bas) - pencere_bas + 1L
    son <- min(end(iz)[j], pencere_son) - pencere_bas + 1L
    sinyal[ilk:son] <- iz$score[j]
  }
  
  pikler <- read.delim(
    pik_dosyasi, header = FALSE, comment.char = "#",
    colClasses = c("character", "integer", "integer", rep("NULL", 7))
  )
  
  # narrowPeak'in başlangıcı 0 tabanlıdır. R koordinatına dönüştür.
  ortusen <- pikler[[1]] %in% c("chr5", "5") &
    pikler[[2]] + 1L <= hedef_son &
    pikler[[3]] >= hedef_bas
  
  hedef_sinyali <- sinyal[konum >= hedef_bas & konum <= hedef_son]
  kayitli <- !is.na(hedef_sinyali)
  
  ozetler[[i]] <- data.frame(
    gruplar[i, ],
    hedefte_pik = any(ortusen),
    kayitli_baz = sum(kayitli),
    toplam_baz = length(hedef_sinyali),
    kayitli_bazlarda_ortalama = if (any(kayitli)) {
      mean(hedef_sinyali[kayitli])
    } else {
      NA_real_
    }
  )
  
  sinyaller[[i]] <- data.frame(
    konum = konum,
    sinyal = sinyal,
    hucre_hatti = gruplar$hucre_hatti[i],
    tedavi = gruplar$tedavi[i]
  )
}

ozet <- do.call(rbind, ozetler)
profil <- do.call(rbind, sinyaller)
print(ozet, row.names = FALSE)
write.csv2(ozet, file.path(klasor, "TERT_ATAC_ozet.csv"), row.names = FALSE)
grafik <- ggplot(profil, aes(x = konum, y = sinyal, colour = tedavi)) +
  annotate(
    "rect", xmin = hedef_bas, xmax = hedef_son,
    ymin = -Inf, ymax = Inf, fill = "pink", alpha = 0.35
  ) +
  geom_line(linewidth = 0.7, na.rm = TRUE) +
  facet_wrap(~ hucre_hatti, ncol = 1) +
  scale_colour_manual(values = c(Kontrol = "#2166AC", Sisplatin = "#B35806")) +
  scale_x_continuous(labels = scales::label_number(big.mark = ".", decimal.mark = ",", accuracy = 1)) +
  labs(
    x = "Kromozom 5 üzerindeki konum (hg38)",
    y = "Yayımlanmış ATAC-seq sinyali",
    colour = "Koşul",
    title = "TERT ilk ekzonu çevresinde kromatin erişilebilirliği",
    subtitle = "Pembe şerit: literatürden eşlenen 36 bazlık CTCF bölgesi"
  ) +
  theme_classic()

print(grafik)

ggsave(
  file.path(klasor, "TERT_ATAC_profili.png"),
  plot = grafik, width = 19, height = 13, units = "cm", dpi = 300,
  bg = "white"
)
# 3. Aday CTCF bölgesine en yakın yayımlanmış ATAC pikini bul

yakin_pikler <- lapply(seq_len(nrow(gruplar)), function(i) {
  dosya <- dosya_bul(gruplar$gsm[i], "\\.narrowPeak(\\.gz)?$")
  
  pik <- read.delim(
    dosya, header = FALSE, comment.char = "#",
    colClasses = c("character", "integer", "integer", rep("NULL", 7))
  )
  names(pik) <- c("kromozom", "bas", "son")
  pik <- subset(pik, kromozom %in% c("chr5", "5"))
  stopifnot(nrow(pik) > 0)
  
  # narrowPeak başlangıcını 1 tabanlı koordinata dönüştür.
  pik$bas <- pik$bas + 1L
  
  mesafe <- pmax(hedef_bas - pik$son - 1L, pik$bas - hedef_son - 1L, 0L)
  en_yakin <- which(mesafe == min(mesafe))
  pencerede <- pik$bas <= pencere_son & pik$son >= pencere_bas
  
  data.frame(
    gsm = gruplar$gsm[i],
    hucre_hatti = gruplar$hucre_hatti[i],
    tedavi = gruplar$tedavi[i],
    pik_bas = pik$bas[en_yakin],
    pik_son = pik$son[en_yakin],
    aradaki_baz = mesafe[en_yakin],
    penceredeki_pik_sayisi = sum(pencerede)
  )
})

yakin_pikler <- do.call(rbind, yakin_pikler)
print(yakin_pikler, row.names = FALSE)
write.csv2(yakin_pikler, file.path(klasor, "TERT_ATAC_en_yakin_pikler.csv"), row.names = FALSE)