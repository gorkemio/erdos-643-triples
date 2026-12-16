# ADIM R1 — Hakem İncelemesi Raporu

İncelenen dosyalar: `AGENTS.md`, `PROBLEM.md`, `docs/API_A.md`, `docs/API_Z.md`, `lineA_ilp/NOTES.md`, `lineA_ilp/README.md`, `lineA_ilp/__init__.py`, `lineA_ilp/model.py`, `lineA_ilp/api.py`, `witnesses/t3_n{20,21,24,25}_construction_*.json`, `ledger/` kayıtları (`audit_ilp/` klasörü bu aşamada boştur). Doğrulama betiği: `reports/R1_check_audit.py`.

---

## Madde 1 — `PROBLEM.md` §1: Yerel Biçim Eşdeğerliği ve Gösterim Uyarısı

**SORUN YOK**

- **Ayrık çiftlerin farklılığı:** `A ∩ B = ∅`, `C ∩ D = ∅`, `A ∪ B = C ∪ D` ve `{A, B} ≠ {C, D}` koşulları altında dört kenarın ikişer ikişer farklı olduğu doğrudur `(a)`: `A = C` ise `B = (A ∪ B) \ A = (C ∪ D) \ C = D`, benzer biçimde `A = D` ise `B = C` olur ve her iki durum `{A, B} = {C, D}` çelişkisini verir.
- **Yerel biçim eşdeğerliği:**
  - `n < 6` iken `[n]` içinde ayrık iki üçlü bulunmadığından hiçbir aile yasak yapı içermez; öte yandan `[n]`'nin 6 elemanlı alt kümesi olmadığından yerel koşul da boş nicelikleme (vacuously true) ile sağlanır `(a)`.
  - `n ≥ 6` iken 6 elemanlı bir `S` kümesinin iki ayrık üçlüye sırasız ayrılışı `min(S)` elemanının yanına kalan 5 elemandan 2 eleman seçilerek tam `C(5, 2) = 10` biçimde elde edilir `(a)`. `F` içinde yasak yapı `A, B, C, D` varsa `S = A ∪ B = C ∪ D` kümesi 6 elemanlıdır ve `{A, B} ≠ {C, D}` bu 10 ayrılıştan ikisinin iki üçlüsünün de `F`'de olduğunu gösterir; tersine bir 6-küme `S` içinde iki farklı ayrılışın ikişer üçlüsü de `F`'deyse bu dört üçlü doğrudan yasak yapı tanımını sağlar `(a)`. Eşdeğerlik ayrıca `reports/R1_check_audit.py` içinde 251 test ailesi üzerinde `tools/verify.py` ile karşılaştırılmıştır `(d)`.
- **Gösterim uyarısı (`f = g + 1` ve `f_r = g`):** `g_3(n)` kaçınan bir ailenin en büyük kenar sayısı olarak tanımlandığından `g_3(n) + 1` kenarlı her aile zorunlu olarak yasak yapı içerir, `g_3(n)` kenarlı en az bir aile ise kaçınır; dolayısıyla zorlama eşiği `f(n; 3) = g_3(n) + 1` eşitliği tutarlıdır `(a)`. `PROBLEM.md` §7'de anılan `[F84]`, `[MV04]`, `[PV09]`, `[HMY26]` ve `[Z26]` kaynaklarındaki sınırların (`n ≡ 1, 5 (mod 20)` için `C(n, 2)` ve `YE(n)`) tamamı en büyük kaçınan aile büyüklüğü olan `f_3(n) = g_3(n)` gösterimiyle uyumludur `(a)`.

---

## Madde 2 — `PROBLEM.md` §3a: Yıldız + Eşleme Yapısının Kaçınma İspatı

**SORUN YOK**

- **Kenar sayısı:** `0`'ı içeren üçlüler (`C(n-1, 2)` adet) ile `{1, ..., n-1}` içindeki ikişer ikişer ayrık `⌊(n-1)/3⌋` üçlü `0`'ı içerip içermemelerine göre ayrık iki kenar sınıfı oluşturur; toplam kenar sayısı `YE(n) = C(n-1, 2) + ⌊(n-1)/3⌋` ve `n = 6..12` için verilen `11, 17, 23, 30, 39, 48, 58` değerleri doğrudur `(a)`.
- **Kaçınma ispatı:** Ailedeki her kenar ya yıldız ya eşleme kenarı olduğundan ayrık bir çift için (i) iki yıldız, (ii) iki eşleme, (iii) bir yıldız + bir eşleme durumları tüm olasılıkları tüketir `(a)`:
  - (i) İki yıldız kenarı `0`'da kesiştiğinden ayrık olamaz `(a)`.
  - (ii) İki eşleme kenarı `M, M'` için `U = M ∪ M'` kümesi `0`'ı içermez; aynı birleşimi veren herhangi bir ayrık çift de `0`'ı içeremeyeceğinden iki eşleme kenarından oluşmalıdır. Eşleme kenarları ikişer ikişer ayrık olduğundan `U` içinde `M` ve `M'` dışında üçüncü bir eşleme kenarı bulunamaz; çift tektir `(a)`.
  - (iii) Yıldız kenarı `S` ve ayrık eşleme kenarı `M` için `0 ∈ U = S ∪ M` ve `|U \ {0}| = 5` olur. Aynı birleşimi veren ayrık bir çift `0 ∈ U` nedeniyle en az bir yıldız kenarı, ayrıklık nedeniyle en fazla bir yıldız kenarı içerir; dolayısıyla bir yıldız kenarı `S'` ve bir eşleme kenarı `M'` biçimindedir. Hem `M` hem `M'` kümesi 5 elemanlı `U \ {0}` alt kümesinin içindedir; iki farklı eşleme kenarı ayrık olup `3 + 3 = 6 > 5` eleman gerektireceğinden `M' = M` ve `S' = U \ M' = U \ M = S` zorunludur `(a)`.

---

## Madde 3 — `PROBLEM.md` §3b: Lemma 5 İspatı ve Tasarım Sayıları

**SORUN YOK**

- **Lemma 5 ispatı:**
  - Farklı bloklar için `|B_i ∩ B_j| ≤ 1` olduğundan `|e_1 ∩ e_2| ≥ 2` sağlayan iki kenar aynı blokta yer alır; özel olarak `|e ∩ e| = 3 ≥ 2` olduğundan her kenar tek bir `F_i` ailesine aittir ve `|F| = Σ_i |F_i|` eşitliği sağlanır `(a)`.
  - Yasak yapı `A, B, C, D` varsayımında `U = A ∪ B = C ∪ D` (`|U| = 6`) ve `{A, B} ≠ {C, D}` olduğundan `C ∉ {A, B}` olur (`C = A` ise `D = B`, `C = B` ise `D = A`). `|C ∩ A| + |C ∩ B| = 3` ve `|C ∩ A| ∈ {1, 2}` olduğundan `A, B` simetrisiyle genelliği bozmadan `|C ∩ A| = 2`, `|C ∩ B| = 1` alınabilir; `D = U \ C` için `|D ∩ A| = 1`, `|D ∩ B| = 2` çıkar `(a)`.
  - İki nokta kesişiminden `A, C ⊆ β_1` ve `B, D ⊆ β_2` elde edilir. `β_1 = β_2` ilgili `F_i`'nin kaçınmasıyla çelişir; `β_1 ≠ β_2` ise `C ∩ B = {p}` için `p ∈ C ⊆ β_1` ve `p ∈ B ⊆ β_2`, `D ∩ A = {q}` için `q ∈ A ⊆ β_1` ve `q ∈ D ⊆ β_2` olup `A ∩ B = ∅` nedeniyle `p ≠ q` ve `|β_1 ∩ β_2| ≥ 2` çelişkisi elde edilir `(a)`.
- **Tablodaki dört sayının karşılaştırması:** `reports/R1_check_audit.py` ve `tools/verify.py` ile dört tanık dosyasının kaçındığı, maksimum klik/blok yapılarının ikişer ikişer en fazla 1 noktada kesiştiği ve tablodaki tüm sayıların birebir tuttuğu doğrulanmıştır (`(a)` ve `(d)`):
  - `n = 21` (`witnesses/t3_n21_construction_210.json`, `PG(2,4)`): 21 adet 5'li blok, `21 · C(5,3) = 210` kenar; `YE(21) = 196`, `C(21,2) = 210` `(a)`.
  - `n = 25` (`witnesses/t3_n25_construction_300.json`, `AG(2,5)`): 30 adet 5'li blok, `30 · C(5,3) = 300` kenar; `YE(25) = 284`, `C(25,2) = 300` `(a)`.
  - `n = 20` (`witnesses/t3_n20_construction_180.json`, `PG(2,4)` eksi 1 nokta): 16 adet 5'li + 5 adet 4'lü blok, `16 · 10 + 5 · 4 = 180` kenar; `YE(20) = 177`, `C(20,2) = 190` `(a)`.
  - `n = 24` (`witnesses/t3_n24_construction_264.json`, `AG(2,5)` eksi 1 nokta): 24 adet 5'li + 6 adet 4'lü blok, `24 · 10 + 6 · 4 = 264` kenar; `YE(24) = 260`, `C(24,2) = 276` `(a)`.
- **İtiraz sayılmayan yazım notu (tablo altı açıklama, satır 85–86):** Tablonun altındaki cümlede `n = 22` (`AG(2,5)`'ten 3 nokta silinmesi) için `(200 < 217)` yazılmıştır. Bir `S(2, 5, v)` tasarımından `s` noktalı `X` kümesi silindiğinde kalan üçlü sayısı, `X` içindeki doğrusal üçlü sayısı `t_3(X)` olmak üzere `C(v, 2) − 6·r·s + 3·C(s, 2) − t_3(X)` formülüyle verilir `(a)`. `AG(2,5)`'te (`v = 25, r = 6, s = 3`) silinen 3 nokta doğrusalsa (`t_3(X) = 1`, ör. `t3_n25_construction_300.json` içindeki `{22, 23, 24}`) kalan kenar sayısı `200`, doğrusal değilse (`t_3(X) = 0`, ör. `{0, 1, 5}`) kalan kenar sayısı `201` olur (`reports/R1_check_audit.py` çıktısı: `counts=[200, 201]`) `(a)`, `(d)`. `201 < 217 = YE(22)` olduğundan cümlenin ana iddiası ("`YE(n)`'den küçük kalır") doğrudur `(a)`; yayında (`WRITEUP`) en büyük kesilmiş alt aile kastediliyorsa `201 < 217` yazılması daha tamdır.

---

## Madde 4 — `PROBLEM.md` §4: Lemma 1–4 ve Lemma 6

**SORUN YOK**

- **Lemma 1 (alt aile):** Yasak yapı tanımı ortam ailesinden bağımsız dört kenar varlığı ifade ettiğinden `F' ⊆ F` içinde yasak yapı olsaydı `F` içinde de olurdu `(a)`.
- **Lemma 2 (indüklenen sınır):** `F[S] ⊆ F` Lemma 1 ile kaçınır; `|S| = k` olduğundan herhangi bir `S → [k]` bijeksiyonu ayrıklığı, birleşimi ve kenar sayısını koruyarak `[k]` üzerinde kaçınan bir aile verir, dolayısıyla `|F[S]| ≤ g_3(k)` `(a)`.
- **Lemma 3 (ortalama üst sınırı):** `n ≥ 4` için her üçlü tam `n − 3` adet `[n] \ {v}` alt kümesinde kaldığından çift sayımla `Σ_v |F[[n] \ {v}]| = (n − 3)|F|` olur; Lemma 2 ile her terim `≤ g_3(n − 1)` olduğundan `n − 3 > 0` ile bölüp tam sayıya yuvarlamak `g_3(n) ≤ ⌊n · g_3(n − 1) / (n − 3)⌋` sınırını verir (`n = 3` değeri §2'de zaten sabittir) `(a)`. Örnek sayılar (`⌊207/6⌋ = 34`, `⌊300/7⌋ = 42`) doğrudur `(a)`.
- **Lemma 4 (en küçük derece):** `F` içindeki her kenar ya `v`'yi içerir ya da `[n] \ {v}` alt kümesindedir; dolayısıyla `deg(v) = |F| − |F[[n] \ {v}]| ≥ m − g_3(n − 1)` (Lemma 2) `(a)`.
- **Lemma 6 (tam yıldız):** `v`'yi içermeyen farklı ve kesişen `A, B ∈ F` kenarları için `|A ∩ B| ∈ {1, 2}`:
  - **Durum 1 (`|A ∩ B| = 2`):** `A = {a, b, c}`, `B = {a, b, d}` (`a, b, c, d, v` birbirinden farklı 5 köşe). **`n ≥ 6` koşulu tam burada kullanılır:** `|[n] \ {a, b, c, d, v}| = n − 5 ≥ 1` olduğundan `y ∉ {a, b, c, d, v}` seçilebilir `(a)` (`n = 5` için lemma yanlıştır: tüm üçlülerden oluşan 10 kenarlı aile kaçınır ama `YE(5) = 7`'yi aşar `(a)`). `{v, d, y}` ve `{v, c, y}` tam yıldız varsayımıyla `F`'dedir; `A ∩ {v, d, y} = ∅`, `B ∩ {v, c, y} = ∅`, birleşimleri `{a, b, c, d, v, y}` kümesine eşittir ve `c ∈ A`, `c ∉ B`, `v ∉ A` olduğundan `{A, {v, d, y}} ≠ {B, {v, c, y}}` yasak yapı verir `(a)`.
  - **Durum 2 (`|A ∩ B| = 1`):** `A = {a, b, c}`, `B = {a, d, e}` (`a, b, c, d, e, v` birbirinden farklı 6 köşe; bu durumun varlığı zaten kendiliğinden `n ≥ 6` gerektirir). Tam yıldızdan `{v, d, e}, {v, b, c} ∈ F` olur; `A ∩ {v, d, e} = ∅`, `B ∩ {v, b, c} = ∅`, birleşimleri `{a, b, c, d, e, v}` kümesine eşittir ve `b ∈ A \ B`, `v ∉ A` olduğundan `{A, {v, d, e}} ≠ {B, {v, b, c}}` yasak yapı verir `(a)`.
  - Sonuçta `v`'yi içermeyen kenarlar `n − 1` elemanlı `[n] \ {v}` kümesi içinde ikişer ikişer ayrıktır ve sayıları en fazla `⌊(n − 1)/3⌋` olabilir; `|F| ≤ C(n − 1, 2) + ⌊(n − 1)/3⌋ = YE(n)` `(a)`.

---

## Madde 5 — `PROBLEM.md` §5: `TAM`, `SIRA` ve `G_k` Güçlendirmelerinin Sağlamlığı

**SORUN YOK**

(`m ≥ 0` tam sayı kenar sayısı olmak üzere:)
- **Tek tek sağlamlık:**
  - `TAM` (`|F| = m`): `|F| ≥ m` kenarlı kaçınan bir aileden `|F| − m` kenar silinerek elde edilen `F' ⊆ F`, Lemma 1 gereği kaçınır ve `|F'| = m` sağlar `(a)`.
  - `SIRA` (`deg(0) ≥ deg(1) ≥ ... ≥ deg(n − 1)`): Köşeleri `F` içindeki dereceleri artmayacak biçimde yeniden adlandıran bijeksiyon `σ : [n] → [n]`, ayrıklığı, birleşimi ve kenar sayısını koruduğundan `σ(F)` yine kaçınır, aynı kenar sayısına sahiptir ve `SIRA` koşulunu sağlar `(a)`.
  - `G_k` (`k < n`, `g_3(k)` kesin): Lemma 2 gereği her kaçınan aile bütün `k`-alt kümelerde `|F[S]| ≤ g_3(k)` eşitsizliğini zaten sağlar; tek bir kaçınan aile bile kesilmez `(a)`.
- **Üçü birlikte sağlamlık:** İşlem sırası kritik ve doğrudur `(a)`: `|F| ≥ m` kenarlı kaçınan `F` ailesinden **önce** kenar silinerek `|F'| = m` sağlayan kaçınan `F'` elde edilir (`TAM`); **sonra** köşeler `F'` içindeki derecelerine göre yeniden adlandırılarak `F'' = σ(F')` kurulur. Yeniden adlandırma kenar sayısını değiştirmeyeceğinden `|F''| = m` (`TAM`) korunur, `F''` izomorfizm altında kaçınmaya devam eder ve `SIRA`'yı sağlar. `G_k` kısıtları köşe permütasyonları altında değişmez olup her kaçınan aile için geçerli olduğundan (Lemma 2) `F''` bütün `G_k` kısıtlarını da aynı anda sağlar `(a)`. Ters yönde güçlendirilmiş modelin her çözümü tanım kısıtlarını ve `|F| = m` koşulunu sağladığından `g_3(n) ≥ m` ile tam eşdeğerlik kurulur `(a)`.

---

## Madde 6 — `PROBLEM.md` §6: Kanıt Zincirinde Döngü ya da Boşluk Denetimi

**SORUN YOK**

- **Döngüsüzlük (DAG):** `KESİN(n)` tanımı (`PROBLEM.md` §6 ve `tools/kitlib.py` içindeki `certified()`), `n` için kullanılan bütün `G_k` bağımlılıklarının sıkı eşitsizlikle `k < n` sağlamasını şart koşar. Doğal sayılar üzerindeki `k < n` bağıntısı sıkı azalan ve iyi sıralı olduğundan kanıt grafiğinde döngü oluşması matematiksel olarak olanaksızdır `(a)`.
- **Taban ve zincir bütünlüğü (boşluksuzluk):**
  - Taban değerleri `n ∈ {3, 4, 5}` için `g_3(n) = C(n, 3)` (ayrık üçlü çifti yok) ve `n = 6` için `g_3(6) = 11` (10 tümleyen üçlü çiftinden en fazla biri tam seçilebilir: `9 · 1 + 2 = 11`, alt sınır `YE(6) = 11`) çözücüsüz, elementer olarak ispatlıdır `(a)` (ayrıca `tools/verify.py --selftest` `n = 6` için tüm `C(20, 12) = 125970` aileyi tarar `(d)`).
  - `ledger/` kayıtlarında `n = 7` (`g_3(7) = 17`) ve `n = 8` (`g_3(8) = 23`) hem A hattında hem B hattında `deps = {}` (yalın model, hiçbir `G_k` ön kabulü olmadan) ile doğrulanmış, alt sınırları `witnesses/` altında `verify.py`'den geçmiştir; ek olarak `n = 7, m = 18` için B hattında yalnızca elementer `G_6 = 11` kullanan DRAT sertifikası mevcuttur `(d)`.
  - `n = 9` adımı yalnızca kesinleşmiş `k ∈ {6, 7, 8}` değerlerine, `n = 10` adımı ise `n = 9` kesinleştikten sonra `k ∈ {6, 7, 8, 9}` değerlerine dayanır; alt ve üst sınır eşleşmeden hiçbir `g_3(n)` değeri `KESİN` kümesine alınmadığından (`kitlib.py` satır 337–339) zincirde boşluk yoktur `(a)`.

---

## Madde 7 — `PROBLEM.md` §8 ve `docs/API_Z.md`: `s_p`, `d_p`, Ağırlıklar ve Ek Kısıtlar

**SORUN YOK**

- **`s_p` ve `d_p` kısıtlarının doğruluğu:** Sabit bir `x ∈ {0, 1}^{E_n}` (yani sabit aile `H`) ve her çift `p = {x, y}` için:
  - Gölge: `p ⊆ e` olan her üçlü `e` için `s_p ≥ x_e` ve `0 ≤ s_p ≤ 1` kısıtları altında, `p ∈ ∂H` ise en az bir `e ⊇ p` için `x_e = 1` olduğundan `s_p = 1` zorlanır; `p ∉ ∂H` ise tüm `e ⊇ p` için `x_e = 0` olduğundan alt sınır `s_p ≥ 0` kalır `(a)`.
  - `D(H)` kümesi: `p`'den ayrık her `{a, b}` çifti için `d_p ≥ x_{x,a,b} + x_{y,a,b} − 1` ve `0 ≤ d_p ≤ 1` kısıtları altında, sağ taraf yalnızca `{x,a,b} ∈ H` ve `{y,a,b} ∈ H` iken `1` değerini alır, diğer tüm durumlarda `≤ 0` kalır; dolayısıyla `p ∈ D(H)` ise `d_p = 1` zorlanır, `p ∉ D(H)` ise alt sınır `d_p ≥ 0` kalır (`n = 3` iken ayrık `{a, b}` yoktur, `D(H) = ∅` ve kısıt kümesi boştur) `(a)`.
- **"Ağırlıklar negatif değilse en iyi çözümde göstergeler tamdır" savı:**
  - `w_shadow > 0` ve `w_d > 0` iken amaç fonksiyonu `2·Σ x_e − w_shadow·Σ s_p − w_d·Σ d_p` maksimize edildiğinden, `p ∉ ∂H` için `s_p > 0` veya `p ∉ D(H)` için `d_p > 0` seçmek amacı mutlaka düşürür; dolayısıyla `s_p, d_p` sürekli `[0, 1]` aralığına gevşetilse bile **her** en iyi çözümde `s_p = 1[p ∈ ∂H] ∈ {0, 1}` ve `d_p = 1[p ∈ D(H)] ∈ {0, 1}` tek türlü olarak sağlanır `(a)`.
  - `w_shadow = 0` ya da `w_d = 0` sınır durumunda (`docs/API_Z.md` satır 35–36'da parantez içinde açıkça belirtildiği gibi: *"Ağırlık 0 ise ilgili değişkenler serbest kalır; bu, amaç değerini değiştirmez"*), sıfır ağırlıklı ve küme dışındaki çiftler için ilgili değişken amaçta `0` katsayılı olduğundan *her* en iyi çözümde `0`'a zorlanmaz; buna karşılık `s_p = 1[p ∈ ∂H]`, `d_p = 1[p ∈ D(H)]` ataması yine bir en iyi (ve tam sayılı) çözümdür ve en büyük amaç değeri bütün `w_shadow ≥ 0, w_d ≥ 0` değerleri için tam olarak `2|E(H)| − w_shadow·|∂H| − w_d·|D(H)|` değerine eşittir `(a)`. Bu eşitlik `reports/R1_check_audit.py` içinde hem ikili hem sürekli `s_p, d_p` ile 5 ağırlık çifti (`(0,0)` dahil) üzerinde doğrulanmıştır `(d)`.
- **`G_k` (`k ≤ n`) ve `SIRA` neden değeri değiştirmez:**
  - Kesinleşmiş her `k ≤ n` için (`k = n` durumu `|E(H)| ≤ g_3(n)` toplam kenar sınırıdır), Lemma 2 gereği `[n]` üzerindeki **her** kaçınan aile `G_k` kısıtını zaten sağlar; olurlu kaçınan aile kümesi daralmadığından maksimum değer değişmez `(a)`.
  - Herhangi bir köşe permütasyonu `σ` altında `|E(H)|`, `|∂H|` ve `|D(H)|` büyüklüklerinin üçü de değişmezdir (`∂(σ(H)) = σ(∂H)` ve `D(σ(H)) = σ(D(H))`) `(a)`. Dolayısıyla maksimumu gerçekleştiren herhangi bir kaçınan `H` ailesinin köşeleri derecelerine göre azalmayacak biçimde yeniden adlandırıldığında yine kaçınan, `SIRA` ve `G_k` kısıtlarını sağlayan ve aynı amaç değerini veren bir izomorf kopya elde edilir (`zhang_fixed` içinde ise aile sabitlendiğinden `SIRA`'nın kullanılmaması doğrudur) `(a)`.

---

## Madde 8 — `lineA_ilp` Modeli, `NOTES.md` ve `docs/API_A.md` Uyumu

**SORUN YOK**

- **Tanım ve `NOTES.md` ile birebir örtüşme:** `lineA_ilp/model.py` her üçlü için ikili `x_e ∈ {0, 1}` (`C(n, 3)` sütun) ve her 6-kümenin 10 ayrık üçlü ayrılışı için sürekli `y_p ∈ [0, 1]` (`10 · C(n, 6)` sütun) tanımlar; her ayrılış `p = {A, B}` için `x_A + x_B − y_p ≤ 1` (`10 · C(n, 6)` satır) ve her 6-küme `S` için `Σ_{p ∈ P(S)} y_p ≤ 1` (`C(n, 6)` satır) ekler. `solve_max` hiçbir ek kısıt eklemez (`known_g=None, min_edges=None`). Sütun ve satır sayıları ile `n = 6` LP gevşetme değeri (`11.0`) `NOTES.md` ile birebir örtüşmektedir `(a)`, `(d)`.
- **Yardımcı değişkenlerin iki yönü:** Zorunlu olan ileri yön (`x_A = x_B = 1 ⇒ y_p = 1`) `x_A + x_B − y_p ≤ 1` ve `y_p ≤ 1` ile tam kodlanmıştır `(a)`. Ters yön (`y_p ≤ x_A, y_p ≤ x_B`) modele eklenmemiştir ve bunun doğruluğu `NOTES.md` §3'te ispatlanmıştır: herhangi bir olurlu `(x, y)` çözümünde `y'_p = max(0, x_A + x_B − 1)` koymak tüm kısıtları ve amaç değerini koruduğundan `x`-uzayına izdüşüm değişmez `(a)`.
- **`G_k` kısıtlarının yazıldığı kümeler:**
  - `solve_exists` (`api.py` satır 525–526): `gk_min_k=6, gk_max_k=n - 1` ile çağrılır; `known_g` içindeki `6 ≤ k ≤ n − 1` aralığındaki her tam sayı `k` ve `[n]`'nin her `k`-alt kümesi `S` (`combinations(range(n), k)`) için `Σ_{e ⊆ S} x_e ≤ known_g[k]` satırını yazar (`k < 6` ve `k ≥ n` anahtarlarını yoksayar). Bu davranış `docs/API_A.md` ve `NOTES.md` §5 ile birebir uyumludur `(a)`, `(d)`.
  - `feasible_fixed` (`api.py` satır 339–340): `gk_min_k=3, gk_max_k=n` ile `NOTES.md` §5'te belirtildiği gibi verilen `known_g` sözlüğündeki tüm geçerli `G_k` satırlarını denetler `(a)`.
- **`solve_exists` içinde "en az `m`" kısıtı:** `min_edges=m` parametresi `model.py` satır 239–240'ta `m ≤ Σ_e x_e ≤ +∞` kısıtını üretir (`EXACT` ve `SORT` eklenmemiştir ve bu seçim `NOTES.md` §6.1'de ölçümlerle belgelenmiştir); ayrıca `api.py` satır 546'da çıkarılan tam sayılı çözüm üzerinde `len(chosen) >= m` denetimi açıkça yapılır `(a)`.
- **Çözücü toleransları ve iş parçacığı yönetimi:** `_create_solver` (`api.py` satır 167–169) her HiGHS örneğinde `mip_rel_gap = 0.0` ve `mip_abs_gap = 0.0` ayarlarını açıkça uygular (`HiGHS` varsayılanları olan `1e-4` ve `1e-6` devre dışı bırakılmıştır) `(d)`. Çözüm çıkarımında her `x_e` değişkeninin `0` veya `1`'e `1e-5` yakınlığı ve `solve_max` içinde `|dual_bound − objective| < 1e-6` koşulu sınanır; belirsiz her durum `"ERROR"` olarak döner `(a)`. Küresel iş parçacığı zamanlayıcısı `threads` değişiminde `Highs.resetGlobalScheduler(True)` ile sıfırlanmaktadır `(a)`, `(d)`.

---

## "Emin Değilim" İşaretleri

Yoktur; 1–8 maddelerinin tamamı doğrudan matematiksel ispat veya kod/tanık denetimiyle doğrulanmıştır.

VERDICT: NO_OBJECTION
