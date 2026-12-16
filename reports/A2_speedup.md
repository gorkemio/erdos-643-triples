# ADIM A2 Raporu — A Hattı (`solve_exists`) Hızlandırma

## 1. Özet ve Darboğaz Çözümlemesi

Önceki `n = 9, m = 31` (`G = {6: 11, 7: 17, 8: 23}`) ve `n = 10, m = 40` (`G = {6: 11, 7: 17, 8: 23, 9: 30}`) günlükleri incelendiğinde A1 modelindeki üç temel darboğaz saptandı `(d)`:

1. **Sıfır amaç fonksiyonu nedeniyle kör dallanma ve LP yozlaşması:** `solve_exists` sıfır amaç (`Cost = 0`) kullandığı için HiGHS **0 güçlü dallanma (strong branching)** yinelemesi yaptı (`exists_n9_m31`: `0 (strong br.)`) ve sahte maliyet (pseudocost) dallanması devre dışı kaldı. Ayrıca $10\binom{n}{6}$ adet sürekli yardımcı $y_p$ değişkeni amaçta yer almadığından her LP çözümünde yüksek ikil/ilkel yozlaşma oluştu.
2. **LP gevşetmesinin zaten içerdiği yoğun $G_6$ satırları:** Her 6-küme $S$ için $\sum_{e \subseteq S} x_e \le 11$ eşitsizliği, tanım kısıtlarının ((L) ve (A)) LP gevşetmesi tarafından cebirsel olarak zaten ima edilir `(a)`. Buna karşın $n = 9$'da 84 yoğun satır (1.680 sıfır olmayan), $n = 10$'da 210 yoğun satır (4.200 sıfır olmayan) LP matrisini şişirerek hem pivotları hem ağaç aramasını yavaşlattı.
3. **Yoğun $G_{n-1}$ satırları yerine seyrek Lemma 4 derece sınırları:** `TAM (EXACT)` ($\sum_e x_e = m$) altında $G_{n-1}$ ($\sum_{e \subseteq [n]\setminus\{v\}} x_e \le g_3(n-1)$) satırı, Lemma 4'ün köşe derecesi alt sınırına ($\deg(v) \ge m - g_3(n-1)$) cebirsel olarak birebir denktir `(a)`, fakat satır başına sıfır olmayan katsayı sayısı yarıdan aza iner ($n = 9$'da $56 \to 28$; $n = 10$'da $84 \to 36$).

## 2. Seçilen Varsayılan Ayar (`solve_exists`, $m \ge 1$)

`lineA_ilp/model.py` ve `lineA_ilp/api.py` içinde yalnızca `solve_exists` güncellendi (`feasible_fixed` ve `solve_max` davranışı değişmedi):

- **TAM (`EXACT`, `PROBLEM.md` §5):** $m \ge 1$ için $\sum_{e \in E_n} x_e = m$ (`Lemma 1` gereği olurluluğu ve tüm $G_k$ kısıtlarını birebir korur `(a)`; $m \le 0$ için boş aileyi koruyacak biçimde $\sum_e x_e \ge m$'ye düşer).
- **LP-artık $G_6$ satırlarının elenmesi:** `known_g[6] >= 11` ise $G_6$ satırları yazılmaz (tanım kısıtlarının LP gevşetmesi zaten $\sum_{e \subseteq S} x_e \le 11$'i verir `(a)`; `known_g[6] < 11` verilirse yine yazılır).
- **Lemma 4 derece sınırı ile $G_{n-1}$ değişimi (`PROBLEM.md` §4–§5):** `(n - 1) in known_g` ise $G_{n-1}$ yerine cebirsel olarak eşdeğer $\deg(v) \ge m - \text{known\_g}[n-1]$ ($\forall v \in [n]$) yazılır `(a)`. Ara $G_k$ kısıtları ($7 \le k \le n - 2$, ör. $n = 9$ için $G_7$, $n = 10$ için $G_7, G_8$) korunur.
- **Yardımcı çift basıncı amacı + ilk çözümde durdurma:** $\min \sum_{p} y_p$ amacı ve HiGHS `mip_max_improving_sols = 1` seçeneği kullanılır. Olurlu bölge değişmez `(a)`; her LP çözümünde $y_p^* = \max(0, x_A^* + x_B^* - 1)$ tekilleşir, $S_n$ simetrisi korunur ve güçlü dallanma etkinleşir. Olurlu durumda ilk doğrulanmış çözümde (`kSolutionLimit` / `kOptimal`) durur; olursuz durumda `mip_max_improving_sols` tetiklenmez ve tam `INFEASIBLE` kararı aynı dar toleranslarla (`mip_rel_gap = 0`, `mip_abs_gap = 0`, varsayılan sayısal toleranslar) tamamlanır `(a)`.
- **Diğer HiGHS seçenekleri:** Simetri algılama (`mip_detect_symmetry = True`), presolve, kesme düzlemleri, dallanma (`mip_pscost_minreliable = 8`) ve sezgiseller varsayılan değerlerinde bırakıldı (aşağıdaki ölçümlerde varsayılan dışına çıkmanın hızı düşürdüğü görüldü `(d)`).

Tüm eşdeğerlik ispatları `lineA_ilp/NOTES.md` §6'ya İngilizce olarak yazıldı `(a)`.

## 3. Ölçüm Tablosu (Önce / Sonra ve Aday Karşılaştırması)

Tüm ölçümler **aynı makinede**, **`threads = 4`**, `HiGHS 1.16.0`, `mip_rel_gap = 0`, `mip_abs_gap = 0` ve varsayılan sayısal toleranslarla ardışık (çekişmesiz) olarak yapıldı `(d)`.

### 3.1 Ana Aday Karşılaştırması: `(8, 24, G_6 ve G_7)` ile `(9, 31, G_7 ve G_8)`

| Aday ayar | `(8, 24, G_6+G_7)` süre | `(8, 24)` düğüm | `(9, 31, G_7+G_8)` durum (240 sn sınır) | `(9, 31)` süre | `(9, 31)` düğüm | `(9, 31)` açık düğüm (keşif %) |
|---|---:|---:|---|---:|---:|---:|
| **Önce (A1 varsayılan):** `obj=0`, `>= m`, tüm `G_k` | 2,00 sn | 2.542 | `TIME_LIMIT` | 240,00 sn | 111.296 | 186 (%96,62) |
| **Önce (A1, kit girdisi `G_6+G_7+G_8`):** `obj=0`, `>= m` | 2,00 sn | 2.542 | `TIME_LIMIT` | 240,01 sn | 96.006 | 655 (%75,86) |
| `max sum x_e`, `>= m`, `G_7+G_8` (`G_6` yok) | 1,30 sn | 672 | `INFEASIBLE` | 141,60 sn | 46.128 | 0 (%100) |
| `max sum x_e`, `>= m`, `G_6+G_7+G_8` | 1,32 sn | 386 | `INFEASIBLE` | 162,12 sn | 51.826 | 0 (%100) |
| `max sum x_e`, `>= m`, `G_8` yalnız (`G_7` yok) | 1,30 sn | 672 | `TIME_LIMIT` | 240,01 sn | 99.397 | 1.387 (%96,93) |
| `max sum x_e`, `>= m`, `G_7+G_8` + Lemma 4 | 2,21 sn | 1.714 | `INFEASIBLE` | 172,11 sn | 58.096 | 0 (%100) |
| `min sum y_p`, `>= m`, `G_7+G_8` (EXACT yok) | 1,79 sn | 1.693 | `INFEASIBLE` | 109,59 sn | 36.081 | 0 (%100) |
| `min sum y_p`, `EXACT`, `G_7+G_8` (Lemma 4 yok, `G_6` at) | 1,77 sn | 1.464 | `INFEASIBLE` | 235,85 sn | 80.474 | 0 (%100) |
| `min sum y_p`, `EXACT`, `G_6+G_7` + Lemma 4 (`G_6` tutuldu) | 2,19 sn | 1.963 | `INFEASIBLE` | 182,98 sn | 49.139 | 0 (%100) |
| `min sum y_p`, `EXACT`, `G_7+G_8` + Lemma 4 (ikisi birlikte) | 2,36 sn | 2.322 | `TIME_LIMIT` | 240,02 sn | 94.297 | 935 (%99,53) |
| `min sum y_p`, `EXACT`, `d_v <= deg(v)` (tam sayı) + içerme-dışlama `G_{n-2}` | 2,03 sn | 1.324 | `INFEASIBLE` *(çoklu tohumda kararsız; bkz. §3.2)* | 62,07 sn | 22.412 | 0 (%100) |
| `EXACT + SORT` + Lemma 4 (`obj=0`; 30 sn'de %1,01 kaldığı için elendi) | 10,87 sn | 12.581 | `TIME_LIMIT` | 30,00 sn | 7.690 | 64 (%1,01) |
| Yardımcı değişkensiz 4-lü (`x_A+x_B+x_C+x_D <= 3`, `G_6+G_7`) | 19,69 sn | 44.617 | *(n=8'de ~10x yavaş; elendi)* | — | — | — |
| **Sonra (A2 seçilen):** `min sum y_p`, `EXACT`, `G_6>=11` at, `G_7..G_{n-2}` + Lemma 4 | **1,99–2,00 sn** | **1.324** | **`INFEASIBLE`** | **80,21–80,38 sn** | **29.034** | **0 (%100)** |
| **Sonra (A2, kit girdisi `G_6+G_7+G_8`):** (aynı model) | **1,99–2,00 sn** | **1.324** | **`INFEASIBLE`** | **80,31 sn** | **29.034** | **0 (%100)** |

*Not:* Önceki kayıtlı A1 çalıştırması (`ledger/evidence/A_ilp-exists_n9_m31_20261123-121626.json`) **8 iş parçacığı** ile `747,30 sn` ve `472.015` düğüm sürmüştü (B hattı SCIP, 8 iş parçacığı: `202,73 sn`, `41.487` düğüm) `(d)`. Yeni A2 modeli **4 iş parçacığı** ile `80,21–80,38 sn` ve `29.034` düğümde tamamlandı: 4 iş parçacıklı taban modele göre **> 3x hızlanma**, 8 iş parçacıklı eski A1 kaydına göre ise yarı iş parçacığıyla **~9,3x süre ve ~16,3x düğüm azalması** elde edildi `(d)`.

### 3.2 HiGHS Seçenekleri ve Çoklu Tohum (Seed) Tutarlılık Sınaması (`n = 9, m = 31`, `threads = 4`)

Seçilen A2 modeli üzerinde HiGHS seçenekleri ve rastgele tohum duyarlılığı ölçüldü `(d)`:

| Deneme | Durum | Süre | Düğüm | Açık düğüm (keşif %) |
|---|---|---:|---:|---:|
| A2 varsayılan (`seed = 0`, `pscost = 8`, `lp_age = 10`, varsayılan sezgiseller) | `INFEASIBLE` | 80,21–80,38 sn | 29.034 | 0 (%100) |
| A2 + `mip_pscost_minreliable = 4` | `INFEASIBLE` | 91,95 sn | 31.565 | 0 (%100) |
| A2 + `mip_pscost_minreliable = 16` | `INFEASIBLE` | 90,22 sn | 31.515 | 0 (%100) |
| A2 + `mip_lp_age_limit = 5` (95 sn sınır) | `TIME_LIMIT` | 95,01 sn | 47.034 | 774 (%91,54) |
| A2 + `mip_lp_age_limit = 20` (90 sn sınır) | `TIME_LIMIT` | 90,01 sn | 32.235 | 102 (%99,65) |
| A2 + alt-MIP sezgiselleri kapalı (`RENS=F, RINS=F, RRC=F`) | `INFEASIBLE` | 94,63 sn | 35.888 | 0 (%100) |
| A2 + `mip_heuristic_effort = 0.0` | `INFEASIBLE` | 81,22 sn | 28.797 | 0 (%100) |
| A2 + `mip_heuristic_run_feasibility_jump = False` | `INFEASIBLE` | 80,31 sn | 29.034 | 0 (%100) |
| A2 + `parallel = "on"` | `INFEASIBLE` | 80,96 sn | 29.034 | 0 (%100) |
| A2 + `simplex_scale_strategy = 0` | `INFEASIBLE` | 80,55 sn | 29.034 | 0 (%100) |
| A2 + `random_seed = 1` (tamamlandı) | `INFEASIBLE` | 128,74 sn | 44.636 | 0 (%100) |
| A2 + `random_seed = 2` (tamamlandı) | `INFEASIBLE` | 180,43 sn | 53.195 | 0 (%100) |

- Simetri algılamayı kapatmak (`mip_detect_symmetry = False`), seçilen A2 modelinde `(8, 24)` süresini `1,99 sn` (`1.324` düğüm) düzeyinden **`27,26 sn` (`24.372` düğüm, ~13,7x yavaşlama)** düzeyine çıkardığı için açık bırakıldı `(d)`.
- Çoklu tohum denemeleri (`seed = 0, 1, 2`) hızlanmanın tek bir şanslı tohuma değil yapısal iyileşmeye dayandığını göstermektedir: üç tohumun tamamı 240 sn sınırının altında tamamlandı (`80,21–80,38 sn`, `128,74 sn`, `180,43 sn`; ortalama `129,8 sn`; buna karşılık A1 taban modeli 240 sn sonunda hâlâ %75,86'daydı) `(d)`.
- Yardımcı tam sayı derece değişkenli içerme-dışlama adayı (`d_v <= deg(v)` + $G_{n-2}$ içerme-dışlama) `seed = 0`'da `62,07 sn` (`22.412` düğüm) vermesine karşın `seed = 1`'de `140,01 sn` sınırında `TIME_LIMIT` (`59.111` düğüm, %96,71) ve `seed = 2`'de `140,00 sn` sınırında `TIME_LIMIT` (`42.377` düğüm, %98,88) verdi; eşitlik biçimi ($d_v = \deg(v)$) ise presolve'un bir $d_v$'yi elemesiyle $S_9$ simetrisini 8'den 7 üretece düşürdüğü için elendi `(d)`.
- Olurlu sorgularda (`(7, 17)`, `(8, 23)`, `(9, 30)`) A2 modeli `<= 0,01 sn` içinde `0` düğümde doğrulanmış aile döndürmektedir `(d)`.

## 4. Kapı Testi Sonucu

`./py tools/gate.py --line A` çıktısı: `KAPI A: GEÇTİ  (8/8 kontrol geçti)` `(d)`.
Ayrıca `audit_ilp` modülünün `lineA_ilp`'yi içe aktarması nedeniyle gerileme denetimi olarak `./py tools/gate.py --line ZA` da çalıştırıldı: `KAPI ZA: GEÇTİ  (9/9 kontrol geçti)` `(d)`.

## 5. `n = 10, m = 40` İçin Önerilen Komut ve Süre Tahmini

`n = 10` hesabı bu adımda **başlatılmamıştır** (kural gereği kanıt çalıştırmasını kullanıcı terminalden yapar).

### Önerilen çalıştırma sırası (kit kök dizininde)

1. Önce güncellenen `lineA_ilp/` kodunun imzalı kapı kaydını yenilemek ve sıradaki resmi komutu görmek için terminalde `./durum` çalıştırın:
   ```bash
   ./durum
   ```
2. Ardından `./durum` çıktısının verdiği `n = 10, m = 40` A hattı kanıt komutunu, ilerlemeyi canlı görmek için `KIT643_VERBOSE=1` ortam değişkeniyle çalıştırın (kit önceki çalıştırmada `threads = 8` ve 12 saat sınır kullanmıştı):
   ```bash
   KIT643_VERBOSE=1 <./durum'un verdiği n=10 A hattı komutu>
   ```

### `n = 10, m = 40` için süre tahmini *(tahmindir — garanti değildir `(c)`)*

- **Model boyutu değişimi `(a)`:** `n = 10, m = 40, G = {6: 11, 7: 17, 8: 23, 9: 30}` için satır sayısı `2.696 → 2.486`, sıfır olmayan katsayı sayısı `20.280 → 15.600` (`-%23,1`) düzeyine iner (210 artık $G_6$ satırı kalkar, 10 yoğun $G_9$ satırı 10 seyrek Lemma 4 satırıyla değişir).
- **Kaba süre tahmini `(c)`:** Önceki A1 çalıştırması (`exists_n10_m40_20261123-172114.log`, 8 iş parçacığı) `8.732,7 sn` (~2,43 saat) sonunda `1,60M` düğüm ve `6.490` açık düğümle %48,01 keşifteydi (açık düğüm kuyruğu hâlâ büyümekteydi). `n = 9, m = 31` üzerinde gözlenen ~3x–9x hızlanma `n = 10`'a benzer oranda taşınırsa — ki üstel ağaç ölçeklemesi nedeniyle bu **yalnızca kaba bir tahmindir `(c)`** — 8 iş parçacığında:
  - 40 kenarlı bir kaçınan aile **varsa**, ilk çözümde durma (`mip_max_improving_sols = 1`) sayesinde dakikalar–saatler içinde `FEASIBLE` dönebilir `(c)`.
  - 40 kenarlı bir kaçınan aile **yoksa**, tam `INFEASIBLE` kanıtı iyimser olarak **~2–10 saat** aralığında tamamlanabilir; ancak `n = 10` dallanma ağacı `n = 9`'dan daha dik ölçeklenirse 12 saatlik sınırı aşma riski hâlâ vardır `(c)`.

PARTIAL: solve_exists achieved >3x speedup on (9, 31, G_7+G_8) at 4 threads (from >240s TIME_LIMIT / 111k nodes down to 80.38s INFEASIBLE / 29,034 nodes, and ~9.3x faster / 16.3x fewer nodes than the prior 8-thread A1 ledger run with G_6+G_7+G_8); n=10 remains to be run by the user.
