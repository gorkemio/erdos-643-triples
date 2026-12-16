# ADIM H1 Raporu — Sürü ile Sezgisel Arama (`n = 10..19`)

Bu rapor, Erdős #643 (`t = 3`) problemi için `n = 10, 11, ..., 19` değerlerinde yıldız+eşleme alt sınırını `YE(n) = C(n-1, 2) + ⌊(n-1)/3⌋` aşan kaçınan 3-düzgün bir aile bulmaya yönelik sürü tabanlı sezgisel arama kampanyasının sonuçlarını, bağımsız doğrulama özetini, keşfedilen yıldız-dışı `YE(n)` yapılarını ve her yaklaşımda karşılaşılan yapısal duvarları belgelemektedir.

> **Epistemik sınır notu:** Sezgisel arama, kısıtlı alt-model çözümleri ve zaman aşımına uğrayan ILP denemeleri yalnızca **alt sınır** veya **kısıtlı model gözlemi** verir; `g_3(n)` için üst sınır ya da en iyilik kanıtı değildir **(a)**. Bu projede kesinleşmiş `g_3(n)` değerleri yalnızca `ledger/` kayıtlarına dayanır (`g_3(6) = 11` **(a)**; `g_3(7) = 17`, `g_3(8) = 23` DRAT sertifikalı ve iki ILP hattıyla uyuşmalı **(d)**; `g_3(9) = 30` A ve B ILP hatlarıyla uyuşmalı **(d)**; `n ≥ 10` açık).

---

## 1. Özet Tablo (`n = 10..19`)

Sürü boyunca dört arama işçisi (`@anneal`, `@symmetric`, `@designs`, `@extend`) ve bağımsız doğrulayıcı (`@verifier`, Gemini 4 Carbon) çalışmıştır. Toplamda `witnesses/` içindeki **32** dosya (28 temel + 4 yeni ajan tanığı) ve işçi klasörlerindeki **357** aday/tohum dosyası `./py tools/verify.py --stats` ile bağımsız olarak yeniden doğrulanmış ve tamamı `[ OK ]` almıştır **(d)**. Hiçbir `n ∈ {10..19}` için `|F| > YE(n)` olan bir aile bulunamamıştır **(d)**; ayrıca doğrulanmış tüm ailelerde `2|E| − |∂H| − |D(H)| < 0` gözlenmiştir **(d)**.

| `n` | `YE(n)` | Bulunan en iyi | Dosya | Yöntem | Yıldız-dışı `YE(n)`? | Dengeli / düşük dereceli en iyi (`max_deg`) |
|---:|---:|---:|---|---|---|---|
| 10 | 39 | 39 | [t3_n10_construction.json](../witnesses/t3_n10_construction.json) | Yıldız+eşleme (temel yapı); yerel arama / simetri / ILP-LNS 39'u aşamadı **(d)** | Hayır (en iyi yıldız-dışı: 38) | 32 (`20`), 31 (`12`), 30 (`9`, `Z_10`) **(d)** |
| 11 | 48 | 48 | [t3_n11_construction.json](../witnesses/t3_n11_construction.json) | Yıldız+eşleme (temel yapı); yerel arama / simetri / ILP-LNS 48'i aşamadı **(d)** | Hayır (en iyi yıldız-dışı: 47) | 40 (`12`, `@anneal` merdiven) **(d)** |
| 12 | 58 | 58 | [t3_n12_agent_58.json](../witnesses/t3_n12_agent_58.json) | Yıldız-dışı: delinmiş yıldız + 2-yapraklı ayçiçeği + eşleme (`@anneal` tabu/ILS, `@extend`, `@symmetric`, `@designs` ortak bulgu) — açık yapı, denetleyicisiyle **(a)/(d)** | **Evet** (`max_deg = 54 < 55`) | 49 (`13`, `@symmetric` `D3_c4_f0` + LNS & `@anneal`) **(d)** |
| 13 | 70 | 70 | [t3_n13_construction.json](../witnesses/t3_n13_construction.json) | Yıldız+eşleme (temel yapı); yerel arama / simetri / ILP-LNS 70'i aşamadı **(d)** | Hayır (en iyi yıldız-dışı: 69) | 54 (`16`, `@anneal` & `@extend` `PG(2,3)` LNS); 52 (`12`, `PG(2,3)`) **(d)** |
| 14 | 82 | 82 | [t3_n14_construction.json](../witnesses/t3_n14_construction.json) | Yıldız+eşleme (temel yapı); yerel arama / simetri / ILP-LNS 82'yi aşamadı **(d)** | Hayır (en iyi yıldız-dışı: 81) | 65 (`14`, `@symmetric` `Z_13_fix1`, `[14^13, 13]`) **(d)** |
| 15 | 95 | 95 | [t3_n15_agent_95.json](../witnesses/t3_n15_agent_95.json) | Yıldız-dışı: delinmiş yıldız + 2-yapraklı ayçiçeği + eşleme (`@extend` genellemesi; `@anneal`, `@symmetric`, `@designs` yeniden keşfi) — açık yapı, denetleyicisiyle **(a)/(d)** | **Evet** (`max_deg = 90 < 91`) | 79 (`16`, `PG(2,4)-hiperoval + 4` tamamlama) **(d)** |
| 16 | 110 | 110 | [t3_n16_construction.json](../witnesses/t3_n16_construction.json) | Yıldız+eşleme (temel yapı); yerel arama / simetri / ILP-LNS 110'u aşamadı **(d)** | Hayır (en iyi yıldız-dışı: 109) | **92** (`19`, `@symmetric` `V_4` simetrik, `K_4^(3)`-içermeyen; `PG(2,4)-5yay` 90'ı +2 aşar) **(d)** |
| 17 | 125 | 125 | [t3_n17_construction.json](../witnesses/t3_n17_construction.json) | Yıldız+eşleme (temel yapı); yerel arama / simetri / ILP-LNS 125'i aşamadı **(d)** | Hayır (en iyi yıldız-dışı: 124) | 108 (`20`, `PG(2,4)-4yay`) **(d)** |
| 18 | 141 | 141 | [t3_n18_agent_141.json](../witnesses/t3_n18_agent_141.json) | Yıldız-dışı: delinmiş yıldız + 2-yapraklı ayçiçeği + eşleme (`@extend` genellemesi; `@anneal`, `@symmetric`, `@designs` yeniden keşfi) — açık yapı, denetleyicisiyle **(a)/(d)** | **Evet** (`max_deg = 135 < 136`) | 129 (`22`, `PG(2,4)-üçgen`) **(d)** |
| 19 | 159 | 159 | [t3_n19_construction.json](../witnesses/t3_n19_construction.json) | Yıldız+eşleme (temel yapı); yerel arama / simetri / ILP-LNS 159'u aşamadı **(d)** | Hayır (en iyi yıldız-dışı: 158) | 153 (`25`, `PG(2,4)-2 nokta`) **(d)** |

Ek olarak, `@extend`'in derece-kısıtlı ILP sondajında `n = 9` için de aynı yıldız-dışı `YE(9) = 30` ailesi bulunmuş ve [t3_n9_agent_30.json](../witnesses/t3_n9_agent_30.json) olarak kaydedilip doğrulanmıştır **(d)**.

---

## 2. Yıldız+Eşlemeye İzomorf Olmayan `YE(n)` Kenarlı Aileler

`structure/extremal_n7.json` ve `structure/extremal_n8.json` sınıflandırmaları `n = 7` ve `n = 8` için tek ekstremal izomorfizm sınıfının yıldız+eşleme olduğunu DRAT sertifikasıyla göstermektedir **(d)** (`ledger/LOGBOOK.md`). Buna karşılık, bu kampanyada **`n ≡ 0 (mod 3)` (`n ≥ 9`)** değerlerinin tamamı için (`n = 9, 12, 15, 18`) yıldız+eşlemeye izomorf OLMAYAN ve tam `YE(n)` kenarlı kaçınan aileler keşfedilmiş ve doğrulanmıştır **(a)/(d)**.

### Doğrulanan tanık listesi (`AGENTS.md §6` biçiminde)

| `n` | Kenar (`= YE(n)`) | Tanık dosyası | Derece dizisi (`max_deg < C(n-1,2)`) | `verify.py --stats` |
|---:|---:|---|---|---|
| 9 | 30 | [t3_n9_agent_30.json](../witnesses/t3_n9_agent_30.json) | `[27, 9, 8^5, 7, 7]` (`27 < 28`) | `[ OK ]`, `|E|=30, |∂H|=36, |D|=36, 2|E|-|∂H|-|D|=-12` **(d)** |
| 12 | 58 | [t3_n12_agent_58.json](../witnesses/t3_n12_agent_58.json) | `[54, 12, 11^8, 10, 10]` (`54 < 55`) | `[ OK ]`, `|E|=58, |∂H|=66, |D|=66, 2|E|-|∂H|-|D|=-16` **(d)** |
| 15 | 95 | [t3_n15_agent_95.json](../witnesses/t3_n15_agent_95.json) | `[90, 15, 14^11, 13, 13]` (`90 < 91`) | `[ OK ]`, `|E|=95, |∂H|=105, |D|=105, 2|E|-|∂H|-|D|=-20` **(d)** |
| 18 | 141 | [t3_n18_agent_141.json](../witnesses/t3_n18_agent_141.json) | `[135, 18, 17^14, 16, 16]` (`135 < 136`) | `[ OK ]`, `|E|=141, |∂H|=153, |D|=153, 2|E|-|∂H|-|D|=-24` **(d)** |

Dört işçinin tamamı (`@anneal`, `@extend`, `@symmetric`, `@designs`) bu aileleri birbirinden bağımsız yöntemlerle yeniden bulmuş; `@verifier`'ın tam hipergraf izomorfizm denetimi her `n ∈ {9, 12, 15, 18}` için bulunan tüm yıldız-dışı `YE(n)` adaylarının **tek bir izomorfizm sınıfına** ait olduğunu ve `t3_n<n>_construction.json`'a izomorf olmadığını doğrulamıştır **(d)**.

### Yapının tanımı ve kaçındığının elementer ispatı **(a)**

`n = 3k ≥ 9` (`k ≥ 3`) olsun. `[n] \ {0}` kümesini ayrık biçimde bir 5-küme `{u, v, w, x, y}` ile `k − 2` tane ikişer ikişer ayrık üçlüye `M_1, ..., M_{k-2}` ayıralım (`5 + 3(k-2) = 3k - 1 = n - 1`). Aileyi `F = S ∪ L` olarak tanımlayalım:
- `S`: `0` köşesini içeren tüm üçlüler, **yalnızca `{0, x, y}` hariç** (`|S| = C(n-1, 2) − 1`).
- `L`: 2-yapraklı ayçiçeği `P_1 = {u, v, w}`, `P_2 = {u, x, y}` ile ayrık üçlüler `M_1, ..., M_{k-2}` (`|L| = k`).

Toplam kenar sayısı `|F| = C(n-1, 2) − 1 + k = C(n-1, 2) + (k − 1) = C(n-1, 2) + ⌊(n-1)/3⌋ = YE(n)`.

*Kaçındığının ispatı **(a)**:* `F` içinden ayrık bir `{A, B}` çifti ve `U = A ∪ B` (`|U| = 6`) alalım:
1. `0 ∉ U` ise `A, B ∈ L` olmalıdır. `L`'nin bağlı bileşenleri `{P_1, P_2}` (5 köşeli) ve tekil üçlüler `M_i` (3 köşeli) olup `P_1` ile `P_2` kesiştiğinden ayrık çift farklı bileşenlerden seçilir. `U`'nun `{u, v, w, x, y}` ile kesişimi en fazla 3 elemanlı olduğundan (`U = P_1 ∪ M_i` veya `P_2 ∪ M_i` veya `M_i ∪ M_j`), `U` içinde `P_1` ve `P_2` aynı anda bulunamaz; dolayısıyla `U` içindeki `L` kenarı sayısı tam 2'dir ve ayrılış tektir.
2. `0 ∈ U` ise `U`'nun her ayrılışı bir yıldız kenarı `E_0 ∈ S` ve `W := U \ {0}` (`|W| = 5`) içinde kalan bir `E_1 ∈ L` kenarından oluşur. İki farklı ayrılış olsaydı `W` içinde iki farklı `E_1, E'_1 ∈ L` bulunurdu; `|W| = 5 < 6` olduğundan `E_1 ∩ E'_1 ≠ ∅` zorunludur. `L` içinde kesişen tek kenar çifti `{P_1, P_2}`'dir; yani `W = P_1 ∪ P_2 = {u, v, w, x, y}` ve `U = {0, u, v, w, x, y}` olmalıdır. Ancak `P_1`'in `U`'daki tümleyeni `{0, x, y}` olup `{0, x, y} ∉ S` olduğundan bu ayrılış `F` içinde mevcut değildir. Çelişki.

Ayrıca `deg(0) = C(n-1, 2) − 1 < C(n-1, 2)` ve `n ≥ 6` için diğer her köşenin derecesi en fazla `n < C(n-1, 2)` olduğundan `F`, tam yıldız içermez ve yıldız+eşlemeye izomorf değildir. ∎

### Doğrusal alt-aile (hiper-ağaç) sınırı **(a)**

`F`, `[n]` üzerinde kaçınan bir aile ve `v ∈ [n]` herhangi bir köşe olsun (genelliği bozmadan `v = 0`). `L = {e ∈ F : 0 ∉ e}` yıldız-dışı alt aile, `V(L) := ⋃_{e ∈ L} e` (`L` kenarlarının örttüğü, yani `deg_L(x) ≥ 1` olan köşeler kümesi) ve `M_eksik = {{a, b} ⊆ [n] \ {0} : {0, a, b} ∉ F}` eksik yıldız çiftleri olsun. **`L` doğrusal ise** (yani her farklı `A, B ∈ L` için `|A ∩ B| ≤ 1`):
- Ortak köşe `x ∈ V(L)` içeren her farklı `A = {x, a, b}`, `B = {x, c, d} ∈ L` çifti için `U = {0, x, a, b, c, d}` 6-kümesinde `{A, {0, c, d}}` ve `{B, {0, a, b}}` ayrılışlarından en az biri bozulmalıdır; yani `{a, b}` veya `{c, d}` çiftlerinden en az biri `M_eksik`'tedir.
- Dolayısıyla `x`'e değen `deg_L(x) ≥ 1` kenarın karşıt çiftlerinden en fazla biri `M_eksik` dışında kalabilir: en az `deg_L(x) − 1 ≥ 0` tanesi `M_eksik`'tedir.
- `L` doğrusal olduğundan her `{a, b}` çifti en fazla tek bir `A ∈ L` içinde kalır; dolayısıyla bu eksik çift kümeleri farklı `x ∈ V(L)` köşeleri arasında ikişer ikişer ayrıktır.
- Toplamda `|M_eksik| ≥ Σ_{x ∈ V(L)} (deg_L(x) − 1) = 3|L| − |V(L)|`, buradan `|F| = C(n-1, 2) − |M_eksik| + |L| ≤ C(n-1, 2) + |V(L)| − 2|L|`.
- `L`'nin `c(L)` bağlı bileşeninin her biri (`L_i`) için `|V(L_i)| ≤ 2|L_i| + 1` (tümevarım: ilk kenar 3, sonraki her bağlı kenar en fazla 2 yeni köşe ekler; eşitlik yalnızca doğrusal hiper-ağaçlarda) ve `3 c(L) ≤ |V(L)| ≤ n − 1` olduğundan `|V(L)| − 2|L| ≤ c(L) ≤ ⌊(n-1)/3⌋` ve **`|F| ≤ YE(n)`** elde edilir.
- Eşitliğin yıldız-dışı biçimde (`|L| > c(L)`) sağlanması için en az bir bileşenin `≥ 2` kenarlı doğrusal hiper-ağaç (en az 5 köşe) olması gerekir; `c = ⌊(n-1)/3⌋` bileşenin toplam köşe sayısı `≥ 3c + 2 ≤ n − 1` koşulu tam olarak `n − 1 ≡ 2 (mod 3)`, yani **`n ≡ 0 (mod 3)`** iken sağlanır. ∎

İspat `deg_F(0)` üzerine hiçbir varsayım yapmadığından, şu daha güçlü koşulsuz sonuç çıkar: `|F| > YE(n)` sağlayan herhangi bir kaçınan ailede **her** `v ∈ [n]` köşesi için `F[[n] \ {v}]` alt ailesi doğrusal olamaz; yani her `v` için `v`'yi içermeyen en az bir ortak-derecesi 2 (`|A ∩ B| = 2`) kenar çifti bulunmak zorundadır **(a)**.

---

## 3. Denenen Yaklaşımlar ve Tıkanma Nedenleri

### 3.1. Yerel Arama — `@anneal` (`search/anneal/`)

- **Uygulama:** Derlenmiş C çekirdeği (`search/anneal/engine.c`, L2 önbelleğine sığan düz `cnt[1<<n]` 6-küme birleşim sayacı, `O(|F|)` artımlı hamle maliyeti, en fazla 2 iş parçacığı) ile 5 aşamada toplam **216 iş**, **3.350,4 CPU-iş-saniyesi** (~28 duvar-saati dakikası) ve **586 milyondan fazla** hamle çalıştırıldı **(d)**. Tüm 73 kaydedilmiş aday `./py tools/verify.py` ile `[ OK ]` doğrulandı **(d)**.
- **Yaklaşımlar:**
  1. **Sabit boyutlu ihlal minimizasyonu (`m = YE(n)+1` ve Lemma 6 kısıtlı `max_deg ≤ C(n-1,2)−1` ile `m = YE(n)`):** Çatışma odaklı Tabu Arama + dinamik 6-küme Breakout/PAWS ağırlıkları (`tabu_breakout`) ve periyodik yeniden ısıtmalı sabit boyutlu tavlama (`fixed_sa`, ~3,5M hamle/sn).
  2. **Değişken boyutlu yerel arama ve yapılandırılmış bozma:** Yalnızca `V = 0` üzerinde çalışan Yık-Kur / Yinelemeli Yerel Arama (`ruin_recreate`: 1'e 1 plato yürüyüşü, 1'e 2 takas, 5 açgözlü yeniden kurma sezgisi, yıldız-kıran ve 5-blok enjekte eden yıkım operatörleri) ile yumuşak cezalı tavlama (`var_sa`, ~5M hamle/sn).
  3. **Kademeli merdiven tırmanışı (`ladder.py`) ve 5-doğru kırma sondajı (`deep_probe.py`):** Boş küme, hafif/sert bozulmuş yıldız, çift yıldız, `@designs` (#8/#15), `@symmetric` (#14) ve `@extend` (#18) tohumlarından kenar kenar tırmanış; ayrıca `n = 17..19`'da `PG(2,4)-2` yapısından 1..3 tam 5-doğru (10..30 kenar) bilinçli silinerek 18M–57M hamlelik yeniden arama.
- **Sonuçlar ve tıkanma nedenleri:**
  - `witnesses/t3_n12_agent_58.json` ilk kez burada keşfedildi; dengeli/düşük dereceli alt sınırlar `n = 11` (`40`, `max_deg = 12`), `n = 12` (`49`, `max_deg = 13`), `n = 13` (`54`, `max_deg = 16`) ve `n = 14` (`65`, `max_deg = 17`) için iyileştirildi **(d)**.
  - **Tıkanma 1 (Periyot-3 yakın-yıldız duvarı):** `max_deg ≤ C(n-1,2) − 1` altında `m = YE(n)` için gözlenen en düşük ihlal sayısı `n ≡ (1, 2, 0) (mod 3)` sırasıyla tam `(2, 1, 0)` periyodunu izledi; `m = YE(n) + 1` için en düşük ihlal `(5, 4, 3)` oldu **(d)**. `n = 12, m = 58` için `max_deg ≤ C(11,2) − 2 = 53` kısıtı altında en düşük ihlal `V = 2`'de tıkandı (kaçınan en iyi `57`) **(d)**. Bu tablo Bölüm 2'deki doğrusal hiper-ağaç sınırı ile örtüşmektedir.
  - **Tıkanma 2 (Kesilmiş `PG(2,4)` rijitlik kuyusu, `n = 15..19`):** Merdiven tırmanışı kesilmiş `PG(2,4)`'ün yalnızca `+1` kenar yukarısında yüksek ihlal eşiklerine çarptı: `min_V = 2` (`n=15: 79→80`), `3` (`n=16: 90→91`), `6` (`n=17: 108→109`), `9` (`n=18: 129→130`), `15` (`n=19: 153→154`) **(d)**. 1..3 tam 5-doğru silindikten sonra bile 18M–57M hamlelik tavlama/tabu araması `153` çukuruna geri çöktü **(d)**.

### 3.2. Simetri Dayatılmış Tam Yörünge Araması — `@symmetric` (`search/symmetric/`)

- **Uygulama:** `highspy` (HiGHS 1.16.0, `threads = 2`) üzerinde yörünge-birleşimi 0-1 ILP (`orbit_ilp.py`, `groups.py`) ile öz-çatışan yörüngelerin elenmesi, minimal 2/3/4-yörünge yasak kesitleri ve ortak çift değişkenleri `p_{i,j} ≥ x_i + x_j − 1` kullanıldı. Tüm **114** aday/tohum dosyası `./py tools/verify.py` ile `[ OK ]` doğrulandı **(d)**.
- **Yaklaşımlar:**
  1. **Yaklaşım 1 (Geniş permütasyon grubu taraması, `n = 10..19`):** Döngüsel `Z_n`, dihedral `D_n`, sabit noktalı (`0..4` sabit nokta) ve çok-çevrimli gruplar, direkt çarpımlar ve temel abelyen gruplar (`Z_2^3`, `Z_2^2 × Z_3`, `Z_2^4`, `Z_2 × Z_3^2`), afin/Frobenius grupları `AGL(1, q)` / `AΓL(1, q)`, projektif gruplar `PSL(2, q)` / `PGL(2, q)`, `A_5/S_5`, `A_6/S_6`, `PΓL(3, 4)` nokta-sabitleyicileri (`PG(2,4)\D`, `n = 12, 14..19`) ve `AG(2,5)` 3-doğru sabitleyicileri dahil **1.230 benzersiz üçlü-yörünge ayrışımı** kataloglandı; 1.112'si doğrudan çözüldü (**883** grup-kısıtlı tam çözüm, **229** zaman aşımı = bilinmiyor; 118 yüksek yörüngeli grup Yaklaşım 2A'ya aktarıldı) **(d)**.
  2. **Yaklaşım 2 (İki aşamalı simetri kırma ve gevşetme):** (2A) Küçük `Z_2, Z_3, Z_4, Z_5, V_4` alt gruplarına gevşetme ve `n = 18, 19`'da `PG(2,4)` alt gruplarında Hamming yerel dallanması (`R = 12, 24, 40`); (2B) en iyi simetrik tohumların %65–80 çekirdeklerini dondurup kalan canlı üçlüler (≤260) üzerinde asimetrik HiGHS çekirdek-onarım LNS'si **(d)**.
- **Öne çıkan bulgular ve tıkanma nedenleri:**
  - **`n = 16` için yeni `K_4^(3)`-içermeyen `V_4`-simetrik aile (`|E| = 92`):** [seed_lowdeg_n16_V4_f0_m92.json](../search/symmetric/seeds/seed_lowdeg_n16_V4_f0_m92.json) (`[ OK ]`, `|∂H| = 118`, `|D| = 118`, derece dizisi `[19^4, 17^8, 16^4]`) hiç `K_4^(3)` ve `K_5^(3)` bloğu içermemesine karşın `PG(2,4)-5yay` tasarımını (`90`) +2, `AG(2,4)`'ü (`80`) +12 kenarla aşmaktadır (`< YE(16) = 110`) **(d)**. Bu, Lemma 5 blok birleşimi dışındaki dengeli yapıların kesilmiş düzlemleri geçebildiğinin açık bir örneğidir.
  - **`n = 14` neredeyse-düzenli aile (`|E| = 65`):** `Z_13_fix1` altında derece dizisi `[14^13, 13]` (`PG(2,4)` kesiminden +1 fazla) **(d)**.
  - **Tıkanma 1 (Yüksek simetride öz-çatışma çöküşü):** Büyük geçişli gruplarda (`Frob_Z11_d10`, `Frob_Z17_d16`, `PG24_delBaer_frob336` vb.) yörüngelerin neredeyse tamamı kendi içinde iki ayrık üçlü çiftiyle aynı 6-kümeyi örterek `x_i = 0` ile elenmektedir **(d)**.
  - **Tıkanma 2 (Keskin havza ayrımı):** `n = 16..19`'da `PΓL(3, 4)` sabitleyici alt gruplarının grup-kısıtlı alt-model en büyükleri doğrudan kesilmiş `PG(2,4)` değerlerine (`80, 108, 129, 153`) kilitlenmiştir (`0,01–0,04` sn) **(d)**. `n = 19`'da `Z_3 × Z_2^2` ve `Z_3 : Z_2` altında `PG(2,4)-2` çevresindeki Hamming yarıçapı `R = 12` komşuluğunun grup-kısıtlı alt-model en büyüğü `153` (`0,47–2,90` sn), `R = 24` komşuluğu ise doğrudan yıldız+eşleme havzasına (`159`, `0,59` sn) sıçramıştır; arada `159`'u aşan bir yapı görülmemiştir **(d)**.

### 3.3. Blok Birleşimi, Tasarımlar ve Karışımlar — `@designs` (`search/designs/`)

- **Uygulama:** 4 ayrı tasarım ve tamamlama hattı (`approach1_punctured.py`, `approach2_packings.py`, `approach3_hybrids.py`, `approach4_deep.py`); tüm **45** tohum ve aday dosyası `./py tools/verify.py` ile `[ OK ]` doğrulandı ve `@anneal`'e aktarıldı **(d)**.
- **Yaklaşımlar:**
  1. **Kesilmiş düzlemler + Lemma 5 ötesi tam HiGHS tamamlama ve blok-çözme (Yaklaşım 1 & 4):** `PG(2,4)`, `AG(2,5)`, `PG(2,3)`, `AG(2,4)` düzlemlerinden yapısal olarak farklı nokta kümeleri (doğrusal, yay, hiperoval, Baer `PG(2,2)` alt düzlemi, Hermit unitali, iki doğru) silindi; sabit kenarlara uyumlu ek üçlüler üzerinde tam HiGHS tamamlama ve küçük/büyük blokların çözülerek yeniden optimize edilmesi denendi **(d)**.
  2. **Karışık bloklu doğrusal uzaylar, `K_5` paketlemeleri ve büyük blokta yıldız+eşleme (Yaklaşım 2 & 4A):** Maksimal `K_5` ve `(K_5, K_4)` paketlemeleri, büyük bir `B_0` (`k ≥ 6`) bloğuna yıldız+eşleme yerleştirip dış çiftleri paketleme + tamamlama, çözülebilir tasarımların (`AG(2,3)`, `TD(3,5)`, `KTS(15)`) sonsuzluk noktalarıyla yükseltilmesi **(d)**.
  3. **Lemma 5'i bilinçli kıran örtüşen tasarımlar ve çift-düzlemler (Yaklaşım 3 & 4B):** Çiftleri `λ = 2` örten klasik bidüzlemler `(11, 5, 2)` (110 üçlü havuzu → 39 kenar) ve `GF(2)^4` üzerinde `(16, 6, 2)` (320 havuz → 86 kenar), döngüsel örtüşen 5-bloklar (`n = 10: 35`, `n = 11: 39`, `n = 19: 130`), çift-yıldız ve yakın-yıldız yerel değişim ILP'leri **(d)**.
- **Sonuçlar ve tıkanma nedenleri:**
  - Lemma 5 ötesi tamamlama küçük/orta `n`'de anlamlı kazanç sağladı: `pg24_del6_hyperoval` (`n = 15: 75 → 79`, `+4`), `pg24_del7_ho+1` (`n = 14: 60 → 64`, `+4`), `ag25_del10_two_par` (`n = 15: 55 → 72`, `+17`), `pg24_del9_two_lines` (`n = 12: 28 → 42`, `+14`), `pg24_del11` (`n = 10: 18 → 29`, `+11`) **(d)**.
  - **Tıkanma 1 (Kesişen blokların rijitliği — elementer ispat **(a)**):** `|B_1| ≥ 3`, `|B_2| ≥ 4`, `B_1 ∩ B_2 = {d}` iken iki bloğun tüm üçlüleri `F`'deyse, `a, b ∈ B_1 \ {d}` ve `c ∈ B_2 \ {d}` için `{a, b, c}` çapraz üçlüsü tek başına dahi `F`'ye eklenemez (`p, q ∈ B_2 \ {d, c}` seçildiğinde `U = {a, b, c, d, p, q}` üzerinde `{{a, b, d}, {c, p, q}}` ve `{{a, b, c}, {d, p, q}}` iki farklı ayrılış oluşturur) **(a)**. Bu mekanizmayla uyumlu olarak, test edilen tüm `n = 16..19` kesilmiş `PG(2,4)` yapılarında uyumlu ek üçlü sayısı `0` çıkmıştır **(d)**. `n = 19`'da `PG(2,4)-2`'nin 12 beş-doğrusundan yalnızca 8'ini tutup kalan 249 uyumlu üçlü üzerinde HiGHS çözülünce kısıtlı alt-model `153` değerine ulaştı; `AG(2,4)` çekirdeği (80 kenar) sabitlenip 3 sonsuzluk noktasının tamamı serbest bırakıldığında (409 aday) 45 sn sonunda kısıtlı alt-modelin ikil sınırı `156 < 159` kaldı (yalnızca o sabit çekirdekli alt-model için hesaplamalı gözlem) **(d)**.
  - **Tıkanma 2 (`K_5` paketleme sınırı — elementer ispat **(a)**):** `n = 19`'da ikişer ikişer en fazla bir noktada kesişen 5-blok sayısı en fazla `D(19, 5, 2) = 12`'dir (her köşenin blok derecesi `≤ ⌊18/4⌋ = 4`; tüm dereceler `≤ 3` ise `5b ≤ 57 ⇒ b ≤ 11`; derece-4 bir köşe `v` varsa `v`'nin 4 bloğu 17 köşeyi örter ve `v`'yi içermeyen her 5-blok, `v`'nin 4 bloğundan en fazla birer nokta (toplam ≤ 4 nokta) alabileceğinden dışarıdaki 2 köşeden en az birini içermek zorundadır; bu 2 köşenin her biri en fazla 4 blokta yer alabildiğinden `b ≤ 4 + 8 = 12`) **(a)**. `PG(2,4)` dışındaki 12'li `K_5` paketlemeleri `n = 19`'da yalnızca `137 < 153` kenara tamamlanabildi **(d)**.
  - **Tıkanma 3 (Örtüşen tasarımlarda 6-küme yoğunluğu):** Örtüşen 5-bloklar ve bidüzlemler küçük `n`'de saf Lemma 5 tasarımlarını geçse de (`n = 10: 35 > 29`, `n = 11: 39 > 35`), çift örtüşmeleri birleşim içinde yoğun 6-küme çatışmaları üreterek toplamı `YE(n)`'nin oldukça altında tuttu **(d)**.

### 3.4. Köşe Ekleme, Doğrudan ILP Sondajı ve Büyük Komşuluk Araması — `@extend` (`search/extend/`)

- **Uygulama:** `lineA_ilp/api.py` (`solve_exists`), özel derece-kısıtlı ILP (`degree_bounded_ilp.py`) ve seyrek alt-ILP motoru (`sub_ilp.py`, HiGHS 1.16.0, `threads = 2`). Tüm **125** aday/tohum dosyası `./py tools/verify.py` ile `[ OK ]` doğrulandı **(d)**.
- **Yaklaşımlar:**
  1. **Yaklaşım 1a (`lineA_ilp.api.solve_exists`, `known_g = {6:11, 7:17, 8:23, 9:30}`, `threads = 2`, 300 sn sınır):**
     - `n = 10, m = 40 (YE+1)`: `status = TIME_LIMIT` (**bilinmiyor**), `19.502` düğüm, `300,02` sn (`search/extend/logs/solve_exists_n10_m40.log`) **(d)**.
     - `n = 11, m = 49 (YE+1)`: `status = TIME_LIMIT` (**bilinmiyor**), `1.739` düğüm, `300,12` sn (`search/extend/logs/solve_exists_n11_m49.log`) **(d)**.
  2. **Yaklaşım 1b (Derece-kısıtlı yıldız-dışı ILP'ler, `n = 9, 10, 11`):**
     - `n = 9, m = 30, max_deg ≤ 27`: `13,95` sn (`2.607` düğüm) içinde `FEASIBLE` → [t3_n9_agent_30.json](../witnesses/t3_n9_agent_30.json) bulundu ve `n = 12, 15, 18`'e genellendi **(d)**.
     - `n = 10` (`m = 39`, `max_deg ≤ 35, 20, 15`; `m = 40`, `max_deg ≤ 15, 13`) ve `n = 11` (`m = 48`, `max_deg ≤ 44, 16`; `m = 49`, `max_deg ≤ 16`) olurluluk sondajlarının tamamı 60–90 sn sonunda `TIME_LIMIT` (**bilinmiyor**) verdi **(d)**.
     - Dengeli tohumlar: `n = 9` 8-düzenli `m = 24`, `n = 10` `m = 28` (`max_deg = 10`), `n = 11` `m = 35` (`max_deg = 12`) **(d)**.
  3. **Yaklaşım 2a & 2b (Tam ILP köşe ekleme `n = 8..19` ve çok-komşuluklu ILP-LNS `n = 10..19`):** `witnesses/`, `structure/extremal_n{7,8}.json` ve kesilmiş `PG(2,4)`/`AG(2,5)`/`PG(2,3)` tohumlarından başlayarak köşe ekleme ve `k = 2, 3, 4` tam 5-doğruyu (40 kenara kadar) aynı anda çözüp tüm `C([n], 3)` üzerinden tam alt-ILP ile yeniden doldurma **(d)**.
- **Tıkanma nedenleri:**
  - **Tıkanma 1 (`solve_exists` dal-sınır genişlemesi):** `n = 10` (`C(10,3) = 120` değişken, `210` 6-küme) ve `n = 11` (`165` değişken, `462` 6-küme) için sıfır amaçlı olurluluk modelinde 5 dakikalık bütçe ne çözüm bulmaya ne de ağacı kapatmaya yetti (`TIME_LIMIT` = bilinmiyor) **(d)**.
  - **Tıkanma 2 (`n = 16..19` derin LNS rijitliği):** `n ≤ 13`'te ILP-LNS kesilmiş `PG(2,4)`'ten kolayca yıldız/yakın-yıldız havzasına geçiş yaparken (`24→39`, `30→48`, `39→58`, `48→65`), `n = 16..19`'da tam `k = 4` beş-doğru (40 kenar) birden serbest bırakıldığında dahi kalan sabit-sabit çiftlerin yarattığı çatışma budaması `C([n], 3)` içinden yalnızca `43..97` serbest üçlüyü canlı bırakmakta (ör. `n = 19`'da 816 üçlüden doğru-dışı yalnızca 3–4 üçlü canlı kalmakta) ve HiGHS milisaniyeler içinde (`0,004–0,050` sn) kısıtlı alt-problemin en büyük değerini yine `{90, 108, 129, 153}` olarak döndürmektedir **(d)**.

---

## 4. Genel Değerlendirme ve En Umut Verici Yönler

1. **İki ayrı yapısal havza ve aralarındaki uçurum (`n = 15..19`):** Hem yerel arama (`@anneal`), hem simetri gevşetme (`@symmetric`), hem tasarım tamamlama (`@designs`), hem de derin ILP-LNS (`@extend`) birbirinden bağımsız biçimde iki keskin yerel çekim havzası göstermiştir: (i) yıldız+eşleme havzası (`YE(n)` ve `n ≡ 0 mod 3`'te 2-yapraklı ayçiçeği türevi) ve (ii) kesilmiş `PG(2,4)` tasarım havzası (`n = 15..19`'da `79, 90, 108, 129, 153`) **(d)**. `n = 19`'da kesilmiş `PG(2,4)` yalnızca 6 kenar geride olmasına rağmen (`153` vs `159`), hem kesişen 5-blokların rijitliği **(a)** hem `D(19, 5, 2) = 12` sınırı **(a)** hem de 4 tam 5-doğruyu aynı anda serbest bırakan ILP-LNS'nin `153`'te kilitlenmesi **(d)**, `PG(2,4)-2`'ye küçük yerel oynamalarla `160`'a ulaşılamadığını göstermektedir.
2. **İki umut verici sonraki yön:**
   - **Yön A (Yıldız-dışı, bloksuz / `K_4^(3)`-içermeyen yarı-düzenli yapılar):** `@symmetric`'in `n = 16`'da bulduğu `V_4`-simetrik `K_4^(3)`-içermeyen **92 kenarlı** aile ([seed_lowdeg_n16_V4_f0_m92.json](../search/symmetric/seeds/seed_lowdeg_n16_V4_f0_m92.json)), Lemma 5 blok birleşimi tasarımını (`90`) hiç 4-blok/5-blok kullanmadan geçmiştir **(d)**. Benzer şekilde `n = 17, 18, 19`'da `K_5^(3)` bloklarına yaslanmayan (ör. küçük `Z_2, Z_3, V_4` alt grupları altında veya SAT/CP-SAT tabanlı) küresel aramalar, tasarım rijitlik kuyusundan kaçabilecek tek yapısal aday sınıftır **(c)**.
   - **Yön B (Küçük `n` için sertifikalı üst sınır ve sınıflandırma):** `n = 10` ve `n = 11`'de dört farklı arama yönteminin 586M+ yerel arama hamlesi, 1.230 simetri grubu ve ILP-LNS ile `YE(n)`'yi aşamaması — ve doğrusal alt-aile sınırının **(a)** `n ≢ 0 (mod 3)` değerlerinde doğrusal yıldız-dışı eşitliği dahi dışlaması — `n = 10` (`YE(10) = 39`) için `g_3(10) = 39` olasılığının güçlü bir hedef olduğunu (ancak henüz kanıtlanmadığını **(c)**) göstermektedir; bu yön `ledger/` kanıt düzenindeki A/B hatları ve SAT+DRAT ile ayrıca sınanmalıdır.

WALL: n=10..19 için YE(n)'yi aşan kaçınan aile bulunamadı (n=9,12,15,18 için yıldız-dışı YE(n) tanıkları doğrulandı); en umut verici yön, PG(2,4) blok rijitliğinden bağımsız K_4^(3)-içermeyen/yarı-düzenli küçük-altgrup (Z_2, V_4, Z_3) veya SAT/CP-SAT tabanlı global arama ile n=16..19'da yeni bloksuz yapıları (n=16'daki 92 kenarlı V_4 örneğini genişletmek) ve paralel olarak n=10..11 için sertifikalı üst sınır kanıtını (ledger A/B + SAT+DRAT) kovalamaktır.
