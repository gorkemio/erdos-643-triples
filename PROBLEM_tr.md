# Erdős #643 (t = 3) — kesin problem tanımı

Bu dosya projenin tek matematik kaynağıdır. Burada yazmayan bir varsayım kullanılmaz.
(Belge dili Türkçedir; kod, kod içi açıklamalar ve kod belgeleri İngilizce yazılır — bkz. AGENTS.md.)

## 1. Tanım

- `[n] = {0, 1, ..., n-1}`. Bu projede `t = 3` (kenarlar üçlülerdir).
- **Aile** `F`: `[n]`'nin 3 elemanlı alt kümelerinden (kenarlar) oluşan bir küme.
- **Yasak yapı:** `F` içinde dört kenar `A, B, C, D` öyle ki
  `A ∩ B = ∅`, `C ∩ D = ∅`, `A ∪ B = C ∪ D` ve `{A, B} ≠ {C, D}`.
  (`A = C` ise `B = D` olmak zorundadır; yani iki çift farklıysa dört kenar da farklıdır.)
- `F` yasak yapı içermiyorsa **kaçınan** (avoiding) aile denir.
- **Yerel biçim:** 6 elemanlı her `S ⊆ [n]` kümesinin iki üçlüye ayrılışı 10 tanedir.
  `F` kaçınır ⇔ her `S` için bu 10 ayrılıştan **en fazla birinin iki üçlüsü de** `F`'dedir.
- **Aranan sayı:** `g_3(n)` = `[n]` üzerinde kaçınan bir ailenin en fazla kenar sayısı.

**Gösterim uyarısı (karıştırmak en sık yapılan hatadır).**
- erdosproblems.com: `f(n;t)` = "bu kadar kenar yasak yapıyı zorlar" (eşik). `f(n;3) = g_3(n) + 1`.
- Makaleler ([F84], [PV09], [HMY26], [Z26]): `f_r(n)` = yasak yapısız en büyük aile. `f_3(n) = g_3(n)`.
- Bu projede her şey `g` cinsinden yazılır; bir kaynaktan sayı alırken hangi gösterim olduğu yazılır.

## 2. Bilinen değerler

| n | g_3(n) | Nereden |
|---|---|---|
| 3, 4, 5 | 1, 4, 10 | Elementer: n < 6 iken ayrık iki üçlü yok; her aile kaçınır, g = C(n,3). |
| 6 | 11 | Elementer: 10 tümleyen çiftten en fazla biri tam seçilebilir, 10 + 1 = 11. `tools/verify.py --selftest` bunu tam aramayla da doğrular. |
| 7 | 17 | erdosproblemaday.com/report/643 (hakemsiz, "(d) hesaplamalı" etiketli). Bu kit iki hat + DRAT ile yeniden kanıtlar. |
| 8 | 23 | Aynı rapor. Bu kit iki hat + DRAT ile yeniden kanıtlar. |
| 9 | ? | Kit hazırlanırken referans model (SCIP) "31 kenarlı aile yok" dedi; yani beklenen değer 30. Bu, tek hat ve tek çözücüdür; bu projede iki hatla kanıtlanacak. |
| 10+ | ? | Açık. |

Bu kitte bir değerin **KESİN** (certified) olup olmadığını `ledger/` kayıtları belirler (§6); bu tablo değil.

## 3. Alt sınırlar

### 3a. Yıldız + eşleme (star + matching)

- Yıldız: 0'ı içeren bütün üçlüler → `C(n-1, 2)` kenar.
- Artı: `{1, ..., n-1}` içinde `⌊(n-1)/3⌋` tane ikişer ikişer ayrık üçlü.
- Toplam: **`YE(n) = C(n-1, 2) + ⌊(n-1)/3⌋`**. n = 6, ..., 12 için: 11, 17, 23, 30, 39, 48, 58.

**Kaçındığının ispatı.** Ayrık bir kenar çifti üç türden biri olabilir:
(i) İki yıldız kenarı: olamaz, çünkü ikisi de 0'ı içerir.
(ii) İki eşleme kenarı `M, M'`: birleşimleri 0'ı içermez. Aynı birleşimi veren başka bir ayrık
çift 0'ı içermeyen kenarlardan, yani eşleme kenarlarından oluşmak zorundadır; eşleme kenarları
ayrık olduğundan birleşimin içindeki eşleme kenarları yalnızca `M` ve `M'`'dür. Çift tektir.
(iii) Bir yıldız kenarı `S` ile bir eşleme kenarı `M`: `U = S ∪ M` 0'ı içerir, `|U \ {0}| = 5`.
Aynı birleşimi veren bir çift yine bir yıldız kenarı ve bir eşleme kenarından oluşur. O çiftin
eşleme kenarı `M'`, 5 elemanlı `U \ {0}` kümesinin içindedir; bu kümeye iki ayrık üçlü sığmaz,
dolayısıyla `M' = M`, ardından yıldız kenarı da `U \ M = S` olur. Çift tektir. ∎

`./py tools/verify.py --construct n 3` bu yapıyı üretir.

### 3b. Blok birleşimi (Lemma 5) ve tasarımlar

**Lemma 5 (blok birleşimi).** `B_1, ..., B_r ⊆ [n]` kümeleri ikişer ikişer en fazla bir ortak
eleman içersin (`|B_i ∩ B_j| ≤ 1`). Her `i` için `F_i`, kenarları `B_i`'nin içinde kalan kaçınan
bir aile olsun. O zaman `F = F_1 ∪ ... ∪ F_r` kaçınır. Sonuç: `g_3(n) ≥ Σ_i g_3(|B_i|)`.

*İspat.* İki farklı blok en fazla bir noktada kesiştiğinden, iki ortak noktası olan iki kenar
aynı bloktadır; özel olarak her kenar tek bir bloğa aittir. `F` içinde yasak yapı `A, B, C, D`
olsun, `U = A ∪ B = C ∪ D`. `C ≠ A, B` olduğundan (`C = A` olsaydı `D = B` olurdu) `C`, `A` ve
`B`'yi (2,1) ya da (1,2) eleman sayılarıyla keser; genelliği bozmadan `|C ∩ A| = 2`, `|C ∩ B| = 1`
olsun. O zaman `D = U \ C` için `|D ∩ A| = 1`, `|D ∩ B| = 2`. Buradan `C`, `A` ile aynı blokta
(`β_1`), `D` de `B` ile aynı bloktadır (`β_2`). `β_1 = β_2` ise dört kenar da aynı `F_i`'dedir;
bu, `F_i`'nin kaçınmasıyla çelişir. `β_1 ≠ β_2` ise `C ∩ B`'nin tek elemanı `p` ve `D ∩ A`'nın
tek elemanı `q`, ikisi de `β_1 ∩ β_2` içindedir ve `p ∈ B`, `q ∈ A`, `A ∩ B = ∅` olduğundan
`p ≠ q`; yani `|β_1 ∩ β_2| ≥ 2`, çelişki. ∎

**Uygulama (tasarımlar).** `k ≤ 5` için `g_3(k) = C(k,3)` olduğundan, blokları en fazla 5 elemanlı
olan bir yapıda her bloğun içindeki BÜTÜN üçlüler alınabilir. 5 elemanlı bir blok 10 üçlü verir
ve 10 nokta çiftini örter; yani blokları 5'li olan bir Steiner sistemi `S(2,5,n)` tam `C(n,2)`
üçlü verir. Bu, [F84]'teki örnektir (`n ≡ 1, 5 (mod 20)`).

| n | yapı | kenar | YE(n) | C(n,2) |
|---|---|---|---|---|
| 21 | PG(2,4): 21 doğru, her biri 5 nokta | 210 | 196 | 210 |
| 25 | AG(2,5): 30 doğru, her biri 5 nokta | 300 | 284 | 300 |
| 20 | PG(2,4)'ten bir nokta silinmiş | 180 | 177 | 190 |
| 24 | AG(2,5)'ten bir nokta silinmiş | 264 | 260 | 276 |

Dört aile de `witnesses/` altındadır ve `tools/verify.py`'den geçer. Demek ki **yıldız + eşleme
n = 20, 21, 24, 25 için en iyi değildir.** Aynı iki düzlemden daha fazla nokta silmek n = 17,
18, 19, 22, 23 için YE(n)'den küçük kalır (108 < 125, 129 < 141, 153 < 159, 200 < 217, 231 < 238).

### 3c. Merkezdeki açık soru

`n*` = `g_3(n) > YE(n)` olan en küçük `n`. Bilinen: `g_3(n) = YE(n)` (n = 6, 7, 8; n = 9
bekleniyor) ve `g_3(20) ≥ 180 > 177`. Yani **`n* ∈ [9, 20]`**; g_3(9) = 30 kesinleşince `[10, 20]`.
`n*`'ı daraltmanın iki yolu: (a) bir `n ∈ [10, 19]` için YE(n)'den büyük doğrulanmış bir aile
bulmak (yeni yapı); (b) `g_3(n) = YE(n)` olduğunu kanıtlamak (n = 9, 10, ... için üst sınır).

## 4. Lemmalar

**Lemma 1 (alt aile).** `F` kaçınıyorsa her `F' ⊆ F` de kaçınır.
*İspat:* `F'` içindeki bir yasak yapı, aynı dört kenarla `F` içinde de yasak yapıdır. ∎

**Lemma 2 (indüklenen sınır).** `F` kaçınıyorsa, `k` elemanlı her `S ⊆ [n]` için
`F[S] := {e ∈ F : e ⊆ S}` ailesinin en fazla `g_3(k)` kenarı vardır.
*İspat:* `F[S] ⊆ F` kaçınır (Lemma 1) ve yalnızca `S`'nin elemanlarını kullanır; `S`'yi `[k]` ile
eşleyince `[k]` üzerinde kaçınan bir aile elde edilir. ∎

**Lemma 3 (ortalama üst sınırı).** `g_3(n) ≤ ⌊ n · g_3(n-1) / (n-3) ⌋`.
*İspat:* Her kenar, `n` köşeden tam `n-3` tanesi silindiğinde yerinde kalır:
`Σ_v |F[[n] \ {v}]| = (n-3)·|F|`. Lemma 2 ile her terim `≤ g_3(n-1)`. ∎
(Örnek: g(8) = 23 ise g(9) ≤ ⌊9·23/6⌋ = 34; g(9) = 30 ise g(10) ≤ ⌊10·30/7⌋ = 42.)

**Lemma 4 (en küçük derece).** `F` kaçınıyorsa ve `|F| = m` ise her köşe `v` için
`deg(v) = m − |F[[n] \ {v}]| ≥ m − g_3(n-1)`.
(Örnek: n = 9, m = 31, g(8) = 23 ise her köşenin derecesi ≥ 8.)

**Lemma 6 (tam yıldız).** `n ≥ 6` ve `F` kaçınan bir aile olsun. `F`, bir `v` köşesini içeren
BÜTÜN üçlüleri içeriyorsa, `F`'nin `v`'yi içermeyen kenarları ikişer ikişer ayrıktır; dolayısıyla
`|F| ≤ C(n-1,2) + ⌊(n-1)/3⌋ = YE(n)`.
*İspat:* `A ≠ B`, `v`'yi içermeyen ve kesişen iki kenar olsun.
`|A ∩ B| = 2` ise `A = {a,b,c}`, `B = {a,b,d}`; `y ∉ {a,b,c,d,v}` seç (n ≥ 6). `{v,d,y}` ve `{v,c,y}`
yıldız kenarlarıdır ve `A ∪ {v,d,y} = B ∪ {v,c,y} = {a,b,c,d,v,y}`: iki farklı ayrık çift, aynı birleşim.
`|A ∩ B| = 1` ise `A = {a,b,c}`, `B = {a,d,e}`; `A ∪ {v,d,e} = B ∪ {v,b,c} = {a,b,c,d,e,v}`: yine yasak yapı.
İki durumda da çelişki. Ayrık üçlülerden `{1..n-1}` içine en fazla `⌊(n-1)/3⌋` tane sığar. ∎

(Lemma 5, §3b'dedir.)

## 5. İzin verilen güçlendirmeler

"`[n]` üzerinde en az `m` kenarlı kaçınan aile var mı?" sorusunu çözerken modele yalnızca şu
üç tür ek kısıt konabilir. Başka bir ek kısıt (yeni simetri kırma, budama) ancak yazılı ispatı
hakem adımından (R1) geçtikten sonra kullanılabilir.

- **TAM (kodda: EXACT):** kenar sayısı tam olarak `m`. (Lemma 1: `≥ m` kenarlı kaçınan aile
  varsa, kenar silerek tam `m` kenarlısı da vardır.)
- **G_k:** `g_3(k)` değeri KESİN olan her `k < n` için: her `k` elemanlı `S` için `|F[S]| ≤ g_3(k)`.
  (Lemma 2. `k = n-1` hali, TAM ile birlikte, Lemma 4'teki derece sınırına denktir.)
- **SIRA (kodda: SORT):** `deg(0) ≥ deg(1) ≥ ... ≥ deg(n-1)`. (Köşeleri derecelerine göre yeniden adlandırma.)

**Birlikte sağlamlık.** `≥ m` kenarlı kaçınan bir `F` varsa: kenar silerek tam `m` kenarlı
kaçınan `F'` alınır (TAM). Köşeler, dereceleri artmayacak sırada yeniden adlandırılır; elde
edilen `F''` ailesi `F'`'ye izomorftur, yine kaçınır, yine `m` kenarlıdır ve SIRA'yı sağlar.
G_k kısıtları her kaçınan aile için doğrudur (Lemma 2), dolayısıyla `F''` için de doğrudur.
Yani üç kısıt birlikte eklendiğinde de bir çözüm kalır. Tersine, güçlendirilmiş modelin her
çözümü zaten `m` kenarlı kaçınan bir ailedir. Sonuç: güçlendirilmiş model olurlu ⇔ `g_3(n) ≥ m`. ∎

Uygulama notu: SIRA, SAT çözücüler için yararlıdır. ILP çözücülerde çözücünün kendi simetri
algılamasını bozup işi yavaşlatabilir; ölçmeden eklenmez. G_k kısıtları simetriktir ve LP
gevşetmesini sıkılaştırır.

## 6. Kanıt düzeni ("KESİN" ne demek) ve etiketler

- **Alt sınır:** `witnesses/` altında, `tools/verify.py`'den geçen bir aile.
- **Üst sınır, A hattı:** ajanın yazdığı 0-1 modeli (HiGHS). Kod önce kapı testinden
  (`tools/gate.py`) geçer; kanıt çalıştırmasını kullanıcı terminalden yapar.
- **Üst sınır, B hattı:** kitin kendi referans araçları (ayrı yazılmış model, SCIP; ayrıca
  SAT + DRAT sertifikası). Çalışma alanının dışındadır; ajan onları görmez.
- **KESİN(n):** doğrulanmış tanığın kenar sayısı = A hattının üst sınırı = B hattının üst sınırı,
  ve bu kanıtların kullandığı bütün `g_3(k)` değerleri (k < n) de KESİN.
- Zincir: n = 7 ve 8 yalın modelle (hiçbir ön kabul olmadan) kanıtlanır; n = 9, G_7 ve G_8'i;
  n = 10, G_7, G_8 ve G_9'u kullanır.
- **Sınıflandırma:** `./sat N --siniflandir`, tam `g_3(N)` kenarlı kaçınan ailelerin izomorfizm
  sınıflarını listeler; listenin tamlığı DRAT ispatıyla sertifikalıdır.

**Kanıt düzeyi hakkında dürüst not.** ILP çözücülerin "olursuz" kararı kayan noktalı doğrusal
programlamaya dayanır; biçimsel olarak denetlenebilir bir sertifika değildir. Bu yüzden karar,
iki ayrı yazarın iki ayrı modeliyle ve iki farklı çözücüyle (HiGHS, SCIP) alınır ve her model
kapı testinde bağımsız doğrulayıcıyla sınanır. DRAT ispatı olan sonuçlar ise bağımsız bir
denetleyicinin (drat-trim) yeniden oynattığı sertifikaya dayanır.

**Etiketler (raporlarda ve yayında her iddianın yanında):**
(a) elementer ve tam ispatlı · (b) adı verilen bir teoreme dayalı ispat · (c) makul ama
doğrulanmamış · (d) yalnızca hesaplamalı. Tanık + `verify.py` = "açık yapı, denetleyicisiyle".
DRAT'lı sonuç = "hesaplandı ve sertifikalandı". İki ILP hattının uyuşması = (d).

## 7. Literatür ve kaynaklar (durum: Kasım 2026)

- [F84] Z. Füredi, *Hypergraphs in which all disjoint pairs have distinct unions*, Combinatorica 4
  (1984) 161–168. `C(n-1,r-1) + ⌊(n-1)/r⌋ ≤ f_r(n) < (7/2)·C(n,r-1)`; r = 3 için `S(2,5,n)` örneği
  (`f_3(n) ≥ C(n,2)`, n ≡ 1, 5 mod 20); Erdős–Füredi tahmini: büyük n için `f_3(n) ≤ C(n,2)`.
- [MV04] D. Mubayi, J. Verstraëte (2004): `f_r(n) ≤ 3·C(n,r-1) + O(n^{r-2})`.
- [PV09] O. Pikhurko, J. Verstraëte, *The maximum size of hypergraphs without generalized 4-cycles*,
  J. Combin. Theory Ser. A 116 (2009) 637–649. Teorem 2: her n ≥ 1 için `f_3(n) ≤ (13/9)·C(n,2)`.
- [HMY26] Huang, Ma, Yang, *Extremal hypergraphs without generalized 4-cycles*, arXiv:2609.37744
  (Eylül 2026, ön baskı). Her sabit r ≥ 4 ve yeterince büyük n için `f_r(n) = C(n-1,r-1) + ⌊(n-1)/r⌋`.
  Yazarlar r = 3'ü "kalan durum" olarak anar.
- [Z26] L. Zhang, *Extremal 3-uniform hypergraphs without generalized 4-cycles*, arXiv:2610.34038
  (v1, 27 Ekim 2026, ön baskı; teorem numaraları v1'e göredir). Teorem 1.3: her kaçınan 3-düzgün `H` için
  `2|E(H)| ≤ |∂H| + |D(H)|` (§8). Teorem 1.4: her n ≥ 1 için `f_3(n) ≤ C(n,2)`, n ≡ 1, 5 (mod 20) iken eşitlik.
- https://www.erdosproblems.com/643 · https://erdosproblemaday.com/problem/643 · https://erdosproblemaday.com/report/643

**Bu kaynakların bu projedeki yeri.**
- [HMY26] ve [Z26] hakem sürecinden geçmemiş ön baskılardır. Bu projenin kanıt zincirinde
  KULLANILMAZLAR; hiçbir model ya da kısıt onlara dayanamaz.
- [Z26] doğruysa asimptotik soru (t = 3) kapanmıştır: `g_3(n) ≤ C(n,2)` ve sonsuz sayıda n için
  eşitlik. Açık kalan: `n ≢ 1, 5 (mod 20)` için kesin değerler; özellikle küçük n (9, 10, 11, ...).
- Bir makaleden bilgi aktarılırken makale adı + teorem/sayfa numarası yazılır; açılıp
  okunmamış bir kaynaktan iddia aktarılmaz.

## 8. Eşitsizlik denetimi ([Z26] Teorem 1.3'ün küçük n için bağımsız sınaması)

`H`, `[n]` üzerinde 3-düzgün bir aile olsun.
- **Gölge** `∂H`: en az bir kenarın içinde kalan nokta çiftlerinin kümesi.
- **`D(H)`**: şu özellikteki sırasız `{x, y}` çiftlerinin kümesi: `{x, y}`'den ayrık bir `{a, b}`
  çifti vardır ki `{x, a, b}` ve `{y, a, b}` kenarlarının ikisi de `H`'dedir.
- **İddia ([Z26] Teorem 1.3):** `H` kaçınıyorsa `2|E(H)| ≤ |∂H| + |D(H)|`.
  (`|∂H|, |D(H)| ≤ C(n,2)` olduğundan bu, `|E(H)| ≤ C(n,2)` sonucunu verir.)
- **Denetim sayısı:** `Z(n) = max { 2|E(H)| − |∂H| − |D(H)| : H, [n] üzerinde kaçınan aile }`.
  Boş aile 0 verir, yani `Z(n) ≥ 0`. İddia doğruysa `Z(n) = 0`. `Z(n) > 0` çıkarsa en büyükleyen
  aile, Teorem 1.3'e açık bir karşı örnektir.
- Genel ağırlıklı biçim (kapı testinde kullanılır): `W(n; a, b) = max 2|E| − a|∂H| − b|D(H)|`.
- Güvenilir hesap: `tools/verify.py` içindeki `zhang_stats(n, edges)` → `(|E|, |∂H|, |D(H)|)`;
  komut satırından `./py tools/verify.py --stats DOSYA.json`.
- Denetimde izin verilen ek kısıtlar: G_k (KESİN `g_3(k)`, `7 ≤ k ≤ n`; `k = n` hali toplam
  kenar sayısı sınırıdır) ve SIRA (amaç değeri köşelerin adlandırılmasından bağımsızdır; her
  kaçınan ailenin dereceleri sıralı bir izomorf kopyası vardır ve aynı değeri verir). TAM burada
  KULLANILMAZ (amaç kenar sayısı değildir). Aile sabitlenerek yapılan sınamada (`zhang_fixed`)
  SIRA uygulanmaz.
- Kit hazırlanırken: `Z(n) = 0` (n = 4, ..., 7; SCIP, n = 5..7 ayrıca CP-SAT ile). n = 8 açık.
