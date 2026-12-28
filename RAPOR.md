# Ötegezegen Avı: Grup 04 Raporu

| Alan | Değer |
|---|---|
| Grup | 04 |
| Sözcü öğrenci no | 22\*\*\*327 |
| Depo | https://github.com/mehmeter46/openmp-exoplanet-hunt-grup04 |
| Gerçek veri | Sektör 61, `grup04.lcb` |

## 1. Özet

Son strateji, yıldızları azalan maliyet sırasıyla dağıtan bir dış döngü ile yıldız içinde `taskloop` kullanan tek takımlı bir düzendir; çekirdek ayrıca `simd` ile hızlandırılmıştır. 4 çekirdekte seri referansa göre hızlanma G2'de 5,4, G1'de 7,6, G3'te 6,2'dir. Bu değerlerin yaklaşık 2–2,5 katlık bölümü tek thread'deki çekirdek iyileştirmesinden gelmektedir. D kümesinde geri bulma oranı 95/124 (%77) olup seri sürümle aynıdır. Gerçek dilimde 719 yıldızın 71'i güçlü aday çıkmış, bilinen 22 TOI'nin 15'i geri bulunmuş ve 10 aday incelenmiştir.

## 2. Paralelleştirme stratejisi

Tüm stratejiler tek dosyadadır (`kod/bls_paralel.c`) ve `-DSTRATEJI=...` ile seçilir.

- **Z1, dış döngü.** Yıldız döngüsü `static`, `dynamic,1` ve `guided` ile denenmiştir. `guided` ilk parçada birden çok yıldızı aynı thread'e verdiği için karışık uzunluklu G2'de en yavaş sonucu vermiştir (8,2 s).
- **Z2, iç döngü.** `S` ve `C` tamponları paralel bölgenin içinde, 64 bayt hizalı ve thread başına bir kez ayrılır. Kutu sayısı periyotla büyüdüğünden `dynamic` kullanılmıştır. Parça 32 periyottur (G3'te yaklaşık 1–2 ms): sayaca erişim maliyeti yanında önemsizdir, 51.000 periyot da yaklaşık 1.600 parçaya bölündüğü için denge bozulmaz.
- **Z3, indirgeme.** SDE toplamları `reduction(+)`, argmax ise `declare reduction` ile tanımlı (değer, indeks) çiftidir; eşit değerde küçük indeks kazanır. Görevli stratejide bu döngü yıldızın kendi görevi içinde seri koşar, çünkü görev açmak birkaç mikrosaniyelik döngüden pahalıdır.
- **Z4, karar.** Yalnız dış döngü G3'te hiç hızlanmaz (S ≈ 1), G2'de ise en uzun yıldızın süresine takılır (5,4 s). Yalnız iç döngü G1'de her yıldızda paralel bölge açma ve bekleme maliyeti öder. İki düzeyli `parallel for` thread'leri baştan böldüğü için G1'de en yavaş yöntemdir (2,7 s). Seçilen düzende yıldızı kalmayan thread, bölge sonundaki bariyerde uzun yıldızın görevlerini alır; aynı kod üç girdide de çalışır ve aşırı abonelik oluşmaz. `simd` olmadan üç girdinin hiçbirinde açık ara birinci değildir, ama hiçbirinde belirgin biçimde geride de kalmaz.
- **İ1, `simd`.** Kutu indeksi ayrı bir `omp simd` döngüsünde hesaplanır; kutu taramasında 64'lük bloklar önce dallanmasız sınanır, yalnız iyileşme bulunan blok seri döngüyle taranır. Ardışık noktaların aynı kutuya düştüğü eğrilerde öbekler önek toplamı farkıyla eklenir. Bu yol, yalnızca toplamların `double`'da yuvarlamasız olduğu denetlenirse kullanılır.
- **İ2, LPT.** Yıldızlar `n × T` tahminine göre azalan sırada dağıtılır.
- **İ3, `--onbin 10`;** **İ4, detrend'in paralelleştirilmesi;** **İ5, thread bağlama** sonuçları aşağıdadır.

`make vektor` (`-fopt-info-vec`) çıktısından: kutu indeksi ve kutu tarama döngüleri `loop vectorized using 32 byte vectors` olarak bildirilmekte, saçılımlı toplama döngüsü vektörleşmemektedir.

## 3. Ölçüm ortamı

**Tablo 1. Ölçüm ortamı**

| Alan | Değer |
|---|---|
| Sunucu / işlemci modeli | Bulut sanal makinesi (KVM), Intel Xeon @ 2,30 GHz (model 167) |
| Fiziksel çekirdek / mantıksal işlemci / NUMA düğümü | 4 / 4 / 1 (sanal makinenin bildirdiği) |
| Çekirdek türleri (ör. P/E) ve frekans | Tek tür, 2,30 GHz |
| Derleyiciler ve sürümleri | GCC 13.3.0 (libgomp), Clang 18.1.3 (libomp) |
| Derleme bayrakları | `-O3 -march=native -fopenmp` |
| `OMP_PLACES` / `OMP_PROC_BIND` | `cores` / `close` |
| Tekrar sayısı / raporlanan istatistik | 1 ısınma + 5 tekrar / medyan (`bench.h`) |

Makine paylaşımlıdır. Aynı ayarın farklı zamanlarda alınan medyanları G1'de 1,01–1,50 s, G2'de 1,64–2,25 s, G3'te 0,87–1,19 s arasında değişmiştir (`sonuc/olcumler_ek.csv`). Bu nedenle yaklaşık %25'in altındaki farklar yorumlanmamıştır.

## 4. Süre ve hızlanma

**Tablo 2a. Süre (s), girdi: G1-ffi, derleyici: GCC 13.3** (p = 4: P_fiz = P_mant)

| p | Seri | Dış, `static` | Dış, `dynamic,1` | İç (periyot) | Son strateji (Z4) |
|---|---|---|---|---|---|
| 1 | 7,671 | 7,454 | 9,506 | 7,267 | 3,897 |
| 2 | — | 4,112 | 3,637 | 3,755 | 1,893 |
| 4 | — | 2,337 | 1,919 | 2,275 | 1,013 |

**Tablo 2b. Süre (s), girdi: G2-karisik, derleyici: GCC 13.3** (p = 4: P_fiz = P_mant)

| p | Seri | Dış, `static` | Dış, `dynamic,1` | İç (periyot) | Son strateji (Z4) |
|---|---|---|---|---|---|
| 1 | 12,138 | 10,682 | 10,552 | 10,564 | 4,889 |
| 2 | — | 9,234 | 6,706 | 6,025 | 2,662 |
| 4 | — | 6,604 | 5,389 | 4,068 | 2,252 |

**Tablo 2c. Süre (s), girdi: G3-uzun, derleyici: GCC 13.3** (p = 4: P_fiz = P_mant)

| p | Seri | Dış, `static` | Dış, `dynamic,1` | İç (periyot) | Son strateji (Z4) |
|---|---|---|---|---|---|
| 1 | 5,970 | 6,219 | 5,609 | 5,896 | 3,122 |
| 2 | — | 5,745 | 5,872 | 4,758 | 1,838 |
| 4 | — | 5,488 | 5,744 | 2,182 | 0,959 |

**Tablo 3. Hızlanma S = T_seri / T_p ve verim E = S / p, p = P_fiz = 4**

| Girdi | Dış dyn.: S | Dış dyn.: E | İç: S | İç: E | Son strateji: S | Son strateji: E |
|---|---|---|---|---|---|---|
| G1-ffi | 4,00 | 1,00 | 3,37 | 0,84 | 7,57 | 1,89 |
| G2-karisik | 2,25 | 0,56 | 2,98 | 0,75 | 5,39 | 1,35 |
| G3-uzun | 1,04 | 0,26 | 2,74 | 0,68 | 6,22 | 1,56 |

![Şekil 1](sekil/hizlanma_grup04.png)

*Şekil 1. Seri referansa göre hızlanma. Son stratejinin S = p çizgisini aşması çekirdek iyileştirmesinden gelir.*

Son strateji `simd` çekirdeğini kullandığından E > 1 çıkmaktadır. Çekirdek kazancı ile paralel kazancı ayıran tablo:

| Girdi | T_seri / T_1 | p = 2 | p = 4 |
|---|---|---|---|
| G1-ffi | 1,97 | 2,06 | 3,85 |
| G2-karisik | 2,48 | 1,84 | 2,17 |
| G3-uzun | 1,91 | 1,70 | 3,25 |

**Tablo 4. Verim hızı, p = P_fiz = 4, son strateji**

| Girdi | yıldız/s | katlama hızı (10⁹ nokta·periyot/s) |
|---|---|---|
| G1-ffi | 63,16 | 1,30 |
| G2-karisik | 3,55 | 2,28 |
| G3-uzun | 1,04 | 2,93 |

**Tablo 5. Karp–Flatt deneysel seri payı e = (1/S − 1/p) / (1 − 1/p)**

| p | G2, son strateji: e | G3, iç: e | G3, iç + paralel detrend (İ4): e | G2, son strateji, T_1'e göre: e |
|---|---|---|---|---|
| 2 | -0,561 | 0,594 | 0,577 | 0,089 |
| 4 | -0,086 | 0,154 | 0,192 | 0,281 |

**Tablo 6. Schedule ve strateji karşılaştırması, p = P_fiz = 4, süre (s)**

| Strateji | G1-ffi | G2-karisik | G3-uzun |
|---|---|---|---|
| Dış, `static` | 2,337 | 6,604 | 5,488 |
| Dış, `dynamic,1` | 1,919 | 5,389 | 5,744 |
| Dış, `guided` | 2,470 | 8,205 | 6,022 |
| Dış, LPT + `dynamic,1` (İ2) | 2,505 | 6,355 | 6,510 |
| İç, chunk = 32 | 2,275 | 4,068 | 2,182 |
| İç içe `parallel for` (2 düzey) | 2,715 | 3,807 | 2,117 |
| task + taskloop (Z4) | 2,107 | 3,893 | 2,359 |
| + `simd` (İ1) | 1,013 | 2,252 | 0,959 |

**Yorum.** Son stratejide e'nin negatif çıkması, seri referanstan daha hızlı bir çekirdek kullanılmasındandır. Son stratejinin kendi T_1 süresine göre hesaplanan e, G2'de 0,09'dan 0,28'e çıkmaktadır. Kodda bu büyüklükte bir seri bölüm yoktur; artış p ile büyüyen bir ek yüke, yani bellek paylaşımına ve makinedeki gürültüye işaret eder. G3'te İ4'ün etkisi ölçülememiştir (0,154 ve 0,192): detrend, periyot taramasının yanında çok kısadır. LPT de G2'de kazanç sağlamamıştır, çünkü sınır dağıtım sırası değil en uzun yıldızın süresidir. LPT ile `dynamic,1` arasındaki fark gürültü sınırındadır; G3'te iki yöntem aynı işi yaptığı hâlde 6,5 ve 5,7 s ölçülmüştür.

**Araştırma ekseni 1, girdi duyarlılığı.** Stratejilerin sırası girdiye bağlıdır: seri çekirdekle G1'de `dynamic,1`, G2 ve G3'te iç paralellik içeren yöntemler öndedir.

**Araştırma ekseni 2, derleyici.** Son stratejinin süreleri (s):

| Girdi | GCC, p = 1 | Clang, p = 1 | GCC, p = 4 | Clang, p = 4 |
|---|---|---|---|---|
| G1-ffi | 3,897 | 3,119 | 1,013 | 0,987 |
| G2-karisik | 4,889 | 4,537 | 2,252 | 1,556 |
| G3-uzun | 3,122 | 2,376 | 0,959 | 0,848 |

Clang her satırda daha kısa süre vermiştir; p = 4'te yalnız G2'deki fark gürültü payını aşmaktadır.

**İ5, bağlama.** `cores/close`, `cores/spread` ve `threads/close` üçer kez ölçülmüştür (p = 4). Ayarlar arasındaki fark, aynı ayarın kendi tekrarları arasındaki farktan büyük değildir. Dört çekirdekli, tek NUMA düğümlü ve SMT göstermeyen bir makinede 4 thread her durumda bütün çekirdekleri doldurduğu için bu beklenen sonuçtur.

## 5. Doğruluk ve geri bulma

**Tablo 7. Geri bulma (D-dogrulama, SDE ≥ 7)**

| Sürüm | S/N 5–10 | S/N 10–15 | S/N 15–25 | Tümü | Yanlış alarm | Süre (s), p = 4 |
|---|---|---|---|---|---|---|
| Seri referans | 12/27 (0,44) | 31/36 (0,86) | 52/61 (0,85) | 95/124 (0,77) | 1/70 | — |
| Paralel (son strateji) | 12/27 (0,44) | 31/36 (0,86) | 52/61 (0,85) | 95/124 (0,77) | 1/70 | 36,06 |
| Paralel + `--onbin 10` (İ3) | 12/27 (0,44) | 31/36 (0,86) | 52/61 (0,85) | 95/124 (0,77) | 1/70 | 14,44 |

Tüm ölçümlerde `dogru = 1`'dir. D kümesi ve sentetik provada paralel çıktı seri çıktıyla bayt düzeyinde aynıdır; G2, G3 ve küçük kümede SR spektrumunun tamamı bit düzeyinde karşılaştırılmış ve fark bulunmamıştır. Gerçek dilimin her 20. yıldızında (36 yıldız) çıktı seri kodla aynıdır.

Ön binleme süreyi 2,5 kat kısaltmış, geri bulmayı değiştirmemiştir. Bu kazanç paralelleştirmeden değil, nokta sayısının azalmasından gelir. Kaçırılanların çoğu düşük S/N'li ya da aktif yıldızlardadır: aktif yıldızlarda oran 9/23, sakin yıldızlarda 86/101'dir.

## 6. Gerçek veri sonucu

**Tablo 8. Dilim sonucu**

| Alan | Sentetik prova | Gerçek sektör |
|---|---|---|
| Grup / sektör | 04 / sentetik | 04 / 61 |
| Dilimdeki TIC sayısı / indirilen / atlanan | 100 / 100 / 0 | 719 / 719 / 0 |
| Toplam nokta sayısı | 1.547.033 | 11.208.287 |
| Süre (s), p = P_fiz | 15,54 | 53,64 |
| Güçlü aday sayısı | 58 | 71 |
| Bilinen TOI geri bulma (bulunan / dilimdeki) | 31 / 35 | 15 / 22 |
| `yanlis_pozitif_adayi` / `incelenecek` | 15 / 14 | 48 / 10 |

**Tablo 9. İnceleme formları özeti** (formlar: `inceleme/`)

| TIC | Periyot (g) | Derinlik (ppm) | SDE | Bayraklar | Grubun kararı |
|---|---|---|---|---|---|
| 350274840 | 1,5984 | 1329 | 7,76 | yok | Örten çift yıldız (komşudan karışan ışık) |
| 148340346 | 2,4228 | 505 | 7,95 | yok | Gezegen adayı (sınırda) |
| 238930658 | 0,6938 | 694 | 10,07 | yok | Belirsiz (V biçimi) |
| 155654271 | 0,8468 | 340 | 7,82 | yok | Belirsiz (V biçimi) |
| 132236207 | 2,9813 | 4341 | 7,26 | yok | Belirsiz (S/N 7,2) |
| 391746189 | 0,8954 | 2637 | 8,17 | yok | Belirsiz (geniş çukur) |
| 1601387 | 0,5601 | 1278 | 7,21 | yok | Yıldız değişkenliği |
| 40717334 | 0,9673 | 6636 | 7,94 | yok | Yıldız değişkenliği |
| 142074252 | 12,0536 | 24647 | 9,44 | yok | Aletsel sistematik |
| 266484271 | 5,6631 | 2409 | 7,02 | yok | Gürültü / sistematik |

TIC 350274840'ın periyodu, 44" uzaktaki TOI-151'in periyoduyla (1,59782 g) neredeyse aynıdır. TOI-151, TOI listesinde yakındaki bir örten çiftten kaynaklanan yanlış pozitif olarak kayıtlıdır; bu nedenle çukur büyük olasılıkla komşu örten çiftin karışan ışığıdır. Tek gezegen adayımız TIC 148340346'dır. Bu aday yeni bir keşif değildir, CTOI 148340346.01 olarak önceden bildirilmiştir. Derinlik sektörün iki yarısında yakındır (563 ve 507 ppm) ve ikincil tutulma görülmemektedir; ancak sinyal sınırdadır (S/N 9) ve başka sektör verisiyle doğrulanmalıdır.

Güçlü sinyallerin 11'inin periyodu 11,9–12,1 gün arasındadır ve geçiş anları verinin başına, ortadaki boşluğa ve sonuna denk gelmektedir. Bu yıldızlarda ortak bir aletsel etki olduğu düşünülmektedir. TIC 142074252 bu öbektedir, ancak `ortak_periyot` bayrağının ±%0,1'lik penceresinin dışında kaldığı için `incelenecek` listesine girmiştir.

Bulunamayan 7 TOI'nin 6'sında hattın seçtiği en iyi sinyalin S/N'si 10'un altındadır, yani geçişler gürültüden ayrılamamıştır; yedincisi (TOI-2667.01) listede zaten yanlış pozitiftir. Bulunan TOI-924.01 ve TOI-899.01'de gerçek periyodun üçte biri seçilmiştir.

*This work includes data collected by the TESS mission. Funding for the TESS mission is provided by NASA's Science Mission Directorate.* Veri: TESS SPOC 2 dakikalık ışık eğrileri, MAST, doi:10.17909/t9-nmc8-f686 (Ricker vd., 2015; Jenkins vd., 2016). *This research has made use of the Exoplanet Follow-up Observation Program (ExoFOP; doi:10.26134/ExoFOP5) website, which is operated by the California Institute of Technology, under contract with the National Aeronautics and Space Administration under the Exoplanet Exploration Program.*

## 7. Tartışma

- **`taskloop` hiç hızlanmadı.** İlk sürümde her periyot parçası ayrı bir görevdi ve G3'te p = 4 süresi p = 1 ile aynıydı. libgomp, bekleyen görev sayısı 64·p'yi aşacaksa görevleri üreten thread'de hemen çalıştırmaktadır; G3'te yaklaşık 400 parça vardı. Çözüm: p yardımcı görev açılması ve parçaların `atomic capture` ile ortak bir sayaçtan çekilmesi.
- **`floor` vektörleşmedi.** GCC, `omp simd` yönergesine rağmen `floor` içeren döngüyü vektörleştirmemiştir. Faz negatif olmadığı için aynı değeri veren tam sayıya kesme kullanılınca döngü yaklaşık 3 kat hızlanmıştır.
- **Salt okunur veri ölçeklemeyi bozdu.** Thread'lerin ortak ışık eğrisini okuduğu sürümde G3, p = 2'de 1,65 s sürmüş; her thread'e özel kopya verilince 1,30 s'ye inmiştir. Kesin neden donanım sayaçlarıyla doğrulanmamıştır.
- **Sınırlar.** Ölçümler 4 çekirdekli paylaşımlı bir makinede alınmıştır; daha çok çekirdekte görevli stratejinin üstünlüğünün artması beklenir ama ölçülmemiştir. Daha fazla zaman olsaydı donanım sayaçlarıyla bellek davranışı incelenir ve adaylar başka sektörlerde aranırdı.

## 8. Görev dağılımı

**Tablo 10. Görev dağılımı**

| Öğrenci (ad, no) | Üstlendiği adımlar (Z/İ) | Ortak işe katkısı (indirme, prova, inceleme) |
|---|---|---|
| Mehmet Er, 22\*\*\*327 (sözcü) | İ5 | Ölçümler, rapor / depo yönetimi, teslim formu |
| Ertuğrul Han Şen, 22\*\*\*324 | Z1, Z2, İ2, İ4 | D kümesi doğrulaması, sentetik prova |
| Murat Gümüş, 22\*\*\*674 | Z3, Z4, İ1, İ3 | Gerçek dilim, aday incelemesi |

## 9. Hazır kod ve yapay zekâ beyanı

Bu çalışmada `kod/bls_paralel.c`, forkladığımız projedeki `kod/bls_seri.c` dosyası temel alınarak yazılmıştır. Paralel kodun, `kod/Makefile` içindeki yeni hedeflerin ve `kod/olcum.sh` betiğinin yazılmasında, ölçümlerin çalıştırılmasında, tablo ve grafiklerin üretilmesinde, inceleme formlarının (`inceleme/`) doldurulmasında ve raporun hazırlanmasında Claude Code (Anthropic) kullanılmıştır. Bütün değişiklikler grup üyeleri tarafından incelenmiş, paralel sürümün çıktıları seri referansla karşılaştırılarak test edilmiştir. Başka bir gruptan kod ya da fikir alınmamıştır.
