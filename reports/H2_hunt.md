# ADIM H2 Raporu — `[Z26]` Teorem 1.3 İçin Sürü ile Karşı Örnek Avı (`n = 8..14`)

Bu rapor, hakem sürecinden geçmemiş ön baskı `[Z26]` (L. Zhang, *Extremal 3-uniform hypergraphs without generalized 4-cycles*, arXiv:2610.34038, v1) Teorem 1.3 iddiasına — her kaçınan 3-düzgün $H$ ailesi için
$$2|E(H)| \le |\partial H| + |D(H)| \quad \Longleftrightarrow \quad V(H) := 2|E(H)| - |\partial H| - |D(H)| \le 0$$
eşitsizliğine (`PROBLEM.md` §§1, 7, 8) — yönelik sürü tabanlı karşı örnek avının ve eşitlik durumu ($V(H) = 0$, boş olmayan) analizinin sonuçlarını belgelemektedir.

> **Epistemik sınır notu:** Karşı örnek ($V(H) > 0$) bulamamak `[Z26]` Teorem 1.3'ün doğru olduğu anlamına **gelmez**; yalnızca bu aramada $n = 8, \dots, 14$ için karşı örnek çıkmadığını gösterir **(a)**. Sezgisel yerel arama ve yapısal bozulma taramaları yalnızca alt sınır üretir; zaman aşımına uğrayan ILP çalıştırmaları ($n = 9$) "bilinmiyor" demektir **(a)**. Bu projede "kesin / sertifikalı" sonuçlar yalnızca `ledger/` kayıtlarına dayanır (`ledger/LOGBOOK.md`: $Z(5) = Z(6) = Z(7) = Z(8) = 0$ A ve B hatlarıyla uyuşmalı; $g_3(7) = 17$, $g_3(8) = 23$ DRAT + A/B uyuşmalı; $g_3(9) = 30$ A/B uyuşmalı **(d)**). `search/hunt_exact/` altındaki ajan ILP sayımları bağımsız olarak doğrulanmış ancak `ledger/` imzalı değildir ve **(d)** (tek çözücü + çapraz kontrol) etiketiyle sunulur.

---

## 1. `n = 8..14` Ana Sonuç Tablosu

Sürüdeki dört işçi (`@climb`, `@structured`, `@exact`, `@verifier` [Gemini 4 Carbon]) toplamda `witnesses/` içindeki **32** mevcut tanığı (değiştirilmedi, yeni tanık eklenmedi) ve işçi çıktılarındaki **217** temsilci JSON dosyasını hem `./py tools/verify.py --stats` hem de `PROBLEM.md` §§1, 8 tanımından sıfırdan yazılmış bağımsız betik (`search/hunt_verifier/indep_check.py`) ile çift doğrulamadan geçirmiştir: **0 hata, 0 uyuşmazlık, 0 adet $V(H) > 0$ ailesi** **(d)**.

Aşağıdaki tabloda her $n = 8, \dots, 14$ için boş olmayan aileler arasında bulunan en büyük $V(H)$ değeri (boş aile önemsiz biçimde $V(\emptyset) = 0$ verir **(a)**), bu değeri sağlayan en büyük kenarlı aile, tam destekli (yalıtık köşesiz, $\deg(v) \ge 1$) en iyi aile ve kullanılan yöntem özetlenmiştir.

| `n` | En büyük `V` (boş olmayan) | En büyük kenarlı `V = 0` ailesi (`|E|, |∂H|, |D|`) | Tam destekli en iyi `V` | Yöntem | Doğrulanmış örnek dosya |
|---:|---:|---|---:|---|---|
| 8 | **0** | $T_{3,4} + 1$ yalıtık köşe (`12, 15, 9`) | **$-1$** ($T_{3,5}$: `15, 18, 13`; $K_5 \sqcup K_3$: `11, 13, 10`) | `ledger/` $Z(8)=0$ **(d)**; `@exact` tam ILP **(d)**; `@structured` + `@climb` **(d)** | [n8_v0_c1_T34_iso1_e12.json](../search/hunt_exact/results/n8_v0_c1_T34_iso1_e12.json) |
| 9 | **0** | $2K_5$ (1 köşede kesişen; `20, 20, 20`) | **0** ($2K_5$ 1-kesişimli, `E = 20`) | Lemma 5 **(a)**; `@structured` + `@climb` + `@exact` **(d)** | [n9_v0_2K5_share1_e20.json](../search/hunt_exact/results/n9_v0_2K5_share1_e20.json) |
| 10 | **0** | $2K_5$ (ayrık veya 1-kesişimli+yalıtık; `20, 20, 20`) | **0** ($2K_5$ ayrık, `E = 20`; $K_5+T_{3,3}$, `E = 19`; ov2 $2T_{3,3}$, `E = 18`) | Lemma 5 **(a)**; `@structured` + `@climb` **(d)** | [n10_best_fullsupp_V0_E20.json](../search/hunt_climb/results/final/n10/n10_best_fullsupp_V0_E20.json) |
| 11 | **0** | $K_5 + T_{3,4}$ (1 köşede kesişen; `22, 25, 19`) | **0** ($K_5+T_{3,4}$, `E = 22`; ov2 $T_{3,3}+T_{3,4}$, `E = 21`) | Lemma 5 **(a)**; `@structured` + `@climb` **(d)** | [n11_best_nonempty_V0_E22.json](../search/hunt_climb/results/final/n11/n11_best_nonempty_V0_E22.json) |
| 12 | **0** | $3K_5$ (üçgen kesişimli; `30, 30, 30`) | **0** ($3K_5$ üçgen, `E = 30`; ov2 $3T_{3,3}$, `E = 27`) | Lemma 5 **(a)**; `@structured` + `@climb` **(d)** | [n12_best_nonempty_V0_E30.json](../search/hunt_climb/results/final/n12/n12_best_nonempty_V0_E30.json) |
| 13 | **0** | $3K_5$ (yol/yıldız veya üçgen+yalıtık; `30, 30, 30`) | **0** ($3K_5$ yol/yıldız, `E = 30`; ov2 $2T_{3,3}+T_{3,4}$, `E = 30`) | Lemma 5 **(a)**; `@structured` + `@climb` **(d)** | [n13_best_fullsupp_V0_E30.json](../search/hunt_climb/results/final/n13/n13_best_fullsupp_V0_E30.json) |
| 14 | **0** | $4K_5$ ($K_4$-dual kesişimli; `40, 40, 40`) | **0** ($4K_5$, `E = 40`; ov2 $K_5+3T_{3,3}$, `E = 37`; ov2 $4T_{3,3}$, `E = 36`) | Lemma 5 **(a)**; `@structured` + `@climb` **(d)** | [n14_best_nonempty_V0_E40.json](../search/hunt_climb/results/final/n14/n14_best_nonempty_V0_E40.json) |

### Bilinen yapı sınıflarında `V(H)` karşılaştırması (`n = 8..14`)

| `n` | `PG(2,4)` indüklenen en iyi `V` (`c5,c4,c3`) / kırpılmış `V=0` `|E|` | `AG(2,5)` indüklenen en iyi `V` (`c5,c4,c3`) / kırpılmış `V=0` `|E|` | Tam yıldız `V` (`|E|`) | `YE(n)` `V` (`|E|`) | En iyi $\mathbb{Z}_n$-döngüsel `V` (`|E|`) |
|---:|---|---|---:|---:|---:|
| 8 | $-3$ (`1,0,3`, `E=13`) / kırpma `0` (`E=10`) | $-1$ (`1,0,1`, `E=11`) / kırpma `0` (`E=10`) | $-7$ (`21`) | $-9$ (`23`) | $-8$ (`8`) |
| 9 | $0$ (`2,0,0`, `E=20`) / kırpma `0` (`E=20`) | $0$ (`2,0,0`, `E=20`) / kırpma `0` (`E=20`) | $-8$ (`28`) | $-10$ (`30`) | $-3$ (`3`) |
| 10 | $-4$ (`2,0,4`, `E=24`) / kırpma `0` (`E=20`) | $0$ (`2,0,0`, `E=20`) / kırpma `0` (`E=20`) | $-9$ (`36`) | $-12$ (`39`) | $0$ (`2K_5`, `20`) |
| 11 | $-9$ (`2,0,9`, `E=29`) / kırpma `0` (`E=20`) | $-5$ (`2,0,5`, `E=25`) / kırpma `0` (`E=20`) | $-10$ (`45`) | $-13$ (`48`) | $-11$ (`11`) |
| 12 | $-9$ (`3,0,9`, `E=39`) / kırpma `0` (`E=30`) | $-6$ (`3,0,6`, `E=36`) / kırpma `0` (`E=30`) | $-11$ (`55`) | $-14$ (`58`) | $-4$ (`4`) |
| 13 | $-16$ (`3,0,16`, `E=46`) / kırpma `0` (`E=30`) | $-12$ (`3,0,12`, `E=42`) / kırpma `0` (`E=30`) | $-12$ (`66`) | $-16$ (`70`) | $-13$ (`13`) |
| 14 | $-20$ (`4,2,12`, `E=60`) / kırpma `0` (`E=40`) | $-14$ (`4,1,10`, `E=54`) / kırpma `0` (`E=40`) | $-13$ (`78`) | $-17$ (`82`) | $-14$ (`14`) |

*(Tüm sayısal gözlemler **(d)**; tam yıldız, `YE(n)` ve `PG(2,4)`/`AG(2,5)` indüklenen alt hipergraf formüllerinin elementer ispatları §3'tedir **(a)**.)*

---

## 2. Eşitlik Durumlarının (`V(H) = 0`, Boş Olmayan) Listesi ve Ortak Yapısı

Bu çalışmanın en dikkat çekici yapısal bulgusu, keşfedilen **bütün** boş olmayan $V(H) = 0$ eşitlik ailelerinin ($n \le 8$ için tam liste **(d)**; $n = 8..14$ için sezgisel ve yapısal olarak bulunan tüm sınıflar **(d)**) **yalnızca üç atomik tam destekli bloktan** ve **iki yapıştırma mekanizmasından** oluşmasıdır.

### 2.1. Üç atomik tam destekli `V = 0` bloğu **(a)**

1. **$K_5$ (`s = 5` köşe):** 5 köşe üzerindeki tüm üçlüler. $n = 5 < 6$ olduğundan ayrık kenar çifti yoktur, dolayısıyla kaçınır. $|E| = \binom{5}{3} = 10$, $|\partial H| = \binom{5}{2} = 10$, her $\{x,y\}$ çifti kalan 3 köşedeki herhangi iki köşe ile $D(H)$'ye girer ($|D| = 10$), dolayısıyla $V(K_5) = 20 - 10 - 10 = 0$ **(a)**. Derece dizisi `[6^5]`.
2. **$T_{3,3} = \binom{A}{2} \times B$ (`s = 6` köşe, $|A| = 3, |B| = 3$):** $[6] = A \sqcup B$ ayrışımında $A$'dan 2, $B$'den 1 köşe alan tüm üçlüler.
3. **$T_{3,4} = \binom{A}{2} \times B$ (`s = 7` köşe, $|A| = 3, |B| = 4$):** Aynı yapının $|B| = 4$ hali.

**$T_{3,k}$ ailesinin elementer analizi **(a)**:**
Her $k \ge 1$ için $T_{3,k} = \{\{a_1, a_2, b\} : \{a_1, a_2\} \subseteq A, b \in B\}$ ($|A|=3, |B|=k$) ailesinde her kenar 3 elemanlı $A$'dan 2 köşe içerdiğinden güvercin yuvası ilkesiyle her iki kenar kesişir; dolayısıyla ayrık kenar çifti yoktur ve aile önemsiz biçimde kaçınır. Sayımlar:
- $|E(T_{3,k})| = 3k$.
- $\partial(T_{3,k}) = \binom{A}{2} \cup (A \times B)$, yani $|\partial| = 3 + 3k$ ($B$ içindeki hiçbir çift gölgede değildir).
- $D(T_{3,k})$:
  - $x, y \in A$ için üçüncü $z \in A$ ve herhangi bir $b \in B$ ile $\{x,z,b\}, \{y,z,b\} \in T_{3,k} \implies \{x,y\} \in D$ (3 çift).
  - $x \in A, y \in B$ için $\{x,a,b\}$ kenarı $|\{a,b\}\cap A|=1$, $\{y,a,b\}$ kenarı $|\{a,b\}\cap A|=2$ gerektirir; çelişki $\implies A \times B$ çiftlerinin hiçbiri $D$'de değildir.
  - $x, y \in B$ için herhangi bir $\{a_1, a_2\} \subseteq A$ ile $\{x,a_1,a_2\}, \{y,a_1,a_2\} \in T_{3,k} \implies \{x,y\} \in D$ ($\binom{k}{2}$ çift).
  Dolayısıyla $|D(T_{3,k})| = 3 + \binom{k}{2}$ ve
  $$V(T_{3,k}) = 2(3k) - (3 + 3k) - \left(3 + \binom{k}{2}\right) = -\frac{(k-3)(k-4)}{2}.$$
Bu ifade tam olarak $k \in \{3, 4\}$ için $0$ olur ($T_{3,3}$: `|E|=9, |∂|=12, |D|=6`, derece `[6^3, 3^3]`; $T_{3,4}$: `|E|=12, |∂|=15, |D|=9`, derece `[8^3, 3^4]`), $k \in \{2, 5\}$ için $-1$ verir ($T_{3,2}$: `n=5, E=6`; $T_{3,5}$: `n=8, E=15`) **(a)**.

### 2.2. İki yapıştırma mekanizması

1. **Mekanizma 1 — Lemma 5 blok birleşimi (`|B_i ∩ B_j| ≤ 1`) **(a)**:**
   $H_1, \dots, H_r$, köşe kümeleri ikişer ikişer en fazla 1 noktada kesişen $B_1, \dots, B_r$ blokları üzerinde kaçınan aileler olsun. `PROBLEM.md` §3b Lemma 5 ile $H = \bigcup_i H_i$ kaçınır. Ayrıca iki blok en fazla 1 ortak köşe içerdiğinden ne $\partial(H_i)$ kümeleri ne de $D(H_i)$ kümeleri kesişebilir (herhangi iki $\{x,a,b\}, \{y,a,b\}$ kenarı $\{a,b\}$ çiftini paylaştığından aynı bloğa düşmek zorundadır). Dolayısıyla $|E|$, $|\partial|$ ve $|D|$ tam toplamsaldır ve $V(H) = \sum_i V(H_i)$ olur **(a)**. Özellikle `{K_5, T_{3,3}, T_{3,4}}` bloklarının her Lemma 5 paketlemesi (örneğin `PG(2,4)`, `AG(2,5)`, kısmi $S(2,5,n)$ paketlemeleri ve karma paketlemeler) $V(H) = 0$ verir **(a)**.

2. **Mekanizma 2 — Lemma 5 dışı 2-köşeli yapıştırma (`BB ↔ AB` örtüşmesi) **(a)/(d)**:**
   `T_{3,k}` atomlarında `BB` çiftleri $D \setminus \partial H$ içindeyken `AB` çiftleri $\partial H \setminus D$ içindedir **(a)**. İki blok $H_1, H_2$ yalnızca tek bir $\{u,v\}$ çiftinde kesişecek biçimde, $\{u,v\} \in D(H_1) \setminus \partial(H_1)$ (`BB` çifti) ve $\{u,v\} \in \partial(H_2) \setminus D(H_2)$ (`AB` çifti, örn. $u \in A_2, v \in B_2$) olacak şekilde yapıştırıldığında:
   - $\partial(H_1) \cap \partial(H_2) = \emptyset$ (çünkü $\{u,v\} \notin \partial(H_1)$),
   - $D(H_1) \cap D(H_2) = \emptyset$ (çünkü $\{u,v\} \notin D(H_2)$),
   - $H_1$ ile $H_2$ arasında yeni bir $D$ çifti doğamaz (bunun için iki bloğun birer kenarının $\{u,v\}$ çiftini paylaşması gerekir, ancak $\{u,v\} \notin \partial(H_1)$).
   Dolayısıyla $V(H_1 \cup H_2) = V(H_1) + V(H_2) = 0$ kesinlikle korunur **(a)**. İki $T_{3,k_1}, T_{3,k_2}$ bloğunun bu yapıştırmasında kaçınmanın korunduğu da elementer olarak görülür: her blok kesişen olduğundan ayrık bir kenar çifti mutlaka $e_1 \in H_1, e_2 \in H_2$ biçimindedir; $u,v$ köşelerinin değiş-tokuşu ancak $e_1 = \{a_1, a_1', u\}$ ve $e_2 = \{a_2, a_2', v\}$ iken 6-küme içinde başka bir bölüşüm adayı doğurur, fakat $\{a_2, a_2', u\} = A_2 \notin T_{3,k_2}$ olduğundan ikinci ayrık çift oluşmaz **(a)**. Çoklu bloklu genelleşmiş `BB ↔ AB` yapıştırmalarıyla `active_n = 10..14` üzerinde **94** ek Lemma-5-dışı $V = 0$ izomorfizm sınıfı elde edilmiş ve kaçınma/$V=0$ özellikleri çift doğrulamayla onaylanmıştır **(d)** (örneğin `n = 14`'te $K_5 + 3T_{3,3}$ [`E=37, ∂=46, D=28`] ve $K_5$-içermeyen $4T_{3,3}$ [`E=36, ∂=48, D=24`]).

### 2.3. `n = 3..8` için kesin tam sınıflandırma (`@exact`) **(d)**

`search/hunt_exact/` modülünde, yalıtık köşe silmenin kaçınmayı ve $(|E|, |\partial H|, |D(H)|, V)$ dörtlüsünü değiştirmediği elementer gözlemi **(a)** kullanılarak, her destek boyutu $s \in \{3, \dots, 8\}$ için tam destekli ($\deg(v) \ge 1$) $V(H) \ge 0$ aileleri HiGHS 0-1 ILP (`mip_rel_gap = mip_abs_gap = 0`, `threads = 2`, yörünge dışlama kesmeleriyle, `[HMY26]`/`[Z26]` kullanılmadan) ile tüketici biçimde sayılmıştır **(d)**:

| `n` | En büyük `|E|` (`V ≥ 0`, boş olmayan) | Boş olmayan `V = 0` izomorfizm sınıfı | Tamlık / Çapraz kontrol | Tam destekli `V ≥ 0` sayımı (sınıf / süre / düğüm) | En büyük `V` (tam destekli) | En büyük `V` ($K_5$-birleşimi dışı, boş olmayan) |
|---:|---:|---:|---|---|---:|---:|
| 3 | yok (olursuz) | 0 | Tam (ILP + kaba kuvvet) | `0` / 0,004 sn / 0 | $-1$ ($K_3$, `E=1`) | $-1$ ($K_3$, `E=1`) |
| 4 | yok (olursuz) | 0 | Tam (ILP + kaba kuvvet) | `0` / 0,001 sn / 0 | $-2$ (2 kenar, `E=2`) | $-1$ ($K_3+$yalıtık, `E=1`) |
| 5 | 10 ($K_5$) | 1 | Tam (ILP + kaba kuvvet) | `1` ($K_5$) / 0,06 sn / 5 | $0$ ($K_5$, `E=10`) | $-1$ ($K_3+2$ yalıtık; tam dest. $T_{3,2}$, `E=6`) |
| 6 | 10 ($K_5+1$ iso) | 2 | Tam (ILP + 255.878 aile kaba kuvvet) | `1` ($T_{3,3}$) / 0,18 sn / 117 | $0$ ($T_{3,3}$, `E=9`) | $0$ ($T_{3,3}$, `E=9`) |
| 7 | 12 ($T_{3,4}$) | 3 | Tam (ILP + yalın ILP 4,16 sn) | `1` ($T_{3,4}$) / 2,55 sn / 5.285 | $0$ ($T_{3,4}$, `E=12`) | $0$ ($T_{3,4}$, `E=12`) |
| 8 | 12 ($T_{3,4}+1$ iso) | 3 | Tam (ILP; yalın `E≥13` 66,11 sn olursuz) | **`0`** / 267,16 sn / 283.386 | **$-1$** ($T_{3,5}$, `E=15`; $K_5 \sqcup K_3$, `E=11`) | $0$ ($T_{3,4}+$yalıtık, `E=12`) |

**Sonuç (`n ≤ 8`, **(d)**):** $s \le 8$ için tam destekli boş olmayan $V(H) \ge 0$ aileleri tam olarak üç sınıftır ($K_5$ [$s=5$], $T_{3,3}$ [$s=6$], $T_{3,4}$ [$s=7$]); **`s = 8` köşede tam destekli hiçbir `V ≥ 0` ailesi yoktur** (en iyi tam destekli değer $V = -1$).

### 2.4. `n = 8..14` için keşfedilen `V = 0` sınıflarının dağılımı **(d)**

`@structured` üç atomun tüm Lemma 5 ve `BB ↔ AB` yapıştırmalarını `active_n ≤ 14` için izomorfizme göre sınıflandırarak toplam **146** tam destekli $V = 0$ sınıfı bulmuştur: `3` atom + `49` çok-bloklu Lemma 5 (`7` saf-$K_5$ + `42` karma) + `94` Lemma-5-dışı `BB ↔ AB` 2-köşeli yapıştırma **(d)**. `@climb` yerel araması bunlardan **131** sınıfı (sabit $n$ üzerinde yalıtık köşeli dahil) bağımsız olarak yeniden keşfetmiş ve bu yapıştırma sınıfı dışında **hiçbir** $V = 0$ ailesi bulamamıştır **(d)**.

| `n` | Tam destekli (`active_n = n`) sınıf (`@structured`) | Sabit `n`'de bilinen toplam (`active_n ≤ n`) | `@climb`'in bulduğu izomorfizm sınıfı | Başlıca temsilci `V = 0` aileleri (`|E|, |∂H|, |D|`) |
|---:|---:|---:|---:|---|
| 8 | 0 (tam, `@exact`) | **3** (tam, `@exact`) | 3 | $T_{3,4}$ (`12,15,9`), $K_5$ (`10,10,10`), $T_{3,3}$ (`9,12,6`) + yalıtık köşeler |
| 9 | 1 | ≥ 4 | 4 | $2K_5$ 1-kesişimli (`20,20,20`) + `n ≤ 8` sınıfları |
| 10 | 4 | ≥ 8 | 8 | $2K_5$ ayrık (`20,20,20`), $K_5+T_{3,3}$ 1-kesişimli (2 sınıf, `19,22,16`), ov2 $2T_{3,3}$ (`18,24,12`) |
| 11 | 8 | ≥ 16 | 15 | $K_5+T_{3,4}$ 1-kesişimli (`22,25,19`), ov2 $T_{3,3}+T_{3,4}$ (2 sınıf, `21,27,15`), $K_5+T_{3,3}$ ayrık (`19`), $2T_{3,3}$ 1-kesişimli (`18`) |
| 12 | 9 | ≥ 25 | 17 | $3K_5$ üçgen (`30,30,30`), ov2 $3T_{3,3}$ (`27,36,18`), ov2 $2T_{3,4}$ (`24,30,18`), $K_5+T_{3,4}$ ayrık (`22`) |
| 13 | 25 | ≥ 50 | 32 | $3K_5$ yol/yıldız (`30,30,30`), ov2 $2T_{3,3}+T_{3,4}$ (`30,39,21`), $2K_5+T_{3,3}$ (`29,32,26`), $K_5+2T_{3,3}$ (`28,34,22`) |
| 14 | 96 | ≥ 146 | 52 | $4K_5$ $K_4$-dual (`40,40,40`), ov2 $K_5+3T_{3,3}$ (`37,46,28`), ov2 $4T_{3,3}$ (`36,48,24`), $K_5+T_{3,4}+T_{3,3}$ (`31,37,25`) |

*(Not: $n = 9..14$ için bu listeler bilinen/keşfedilen sınıflardır; $n \ge 9$'da başka tam destekli $V = 0$ atomlarının bulunup bulunmadığı açık sorudur **(c)**.)*

---

## 3. Mevcut Çalışma Alanı Aileleri ve Elementer `V(H)` Formülleri

### 3.1. Çalışma alanındaki tüm mevcut ailelerin değerlendirmesi **(d)**

- **`witnesses/` (32 dosya, tamamı `[ OK ]`):**
  - `V = 0` veren yalnızca 2 tam Steiner sistemi vardır: `PG(2,4)` ([t3_n21_construction_210.json](../witnesses/t3_n21_construction_210.json): `|E|=210, |∂|=210, |D|=210`) ve `AG(2,5)` ([t3_n25_construction_300.json](../witnesses/t3_n25_construction_300.json): `|E|=300, |∂|=300, |D|=300`).
  - Tek nokta silinmiş tasarımlar: `n = 20` (`|E|=180, |∂|=190, |D|=190, V=-20`), `n = 24` (`|E|=264, |∂|=276, |D|=276, V=-24`).
  - `YE(n)` tanıkları (`n = 6..25`): `V = -6, -8, -9, -10, -12, -13, -14, -16, -17, -18, ..., -32`.
  - Yıldız-dışı H1 ajan tanıkları: `t3_n9_agent_30` (`V=-12`), `t3_n12_agent_58` (`V=-16`), `t3_n15_agent_95` (`V=-20`), `t3_n18_agent_141` (`V=-24`).
- **`structure/`:** `extremal_n7.json` (`17, 21, 21, V=-8`), `extremal_n8.json` (`23, 28, 27, V=-9`).
- **H1 arama çıktıları (`search/{anneal,designs,extend,symmetric}`, 357 dosya):** Tamamı `V ≤ -7` (`n=9: -12`, `n=10: -13`, `n=11: -14`, `n=12: -16`, `n=13: -17`, `n=14: -18`).

### 3.2. Gözlemleri açıklayan elementer formüller **(a)**

1. **Ayrık $D$-tanığı engeli:** Bir $\{x, y\} \in D(H)$ çifti iki ayrık $\{a, b\}$ ve $\{c, d\}$ tanık çiftine sahip olsaydı, $\{x,a,b\} \cup \{y,c,d\} = \{y,a,b\} \cup \{x,c,d\}$ yasak yapıyı oluştururdu. Dolayısıyla her $\{x,y\} \in D(H)$ için ortak bağlantı çizgesi $L_H(x) \cap L_H(y)$ kesişendir (bir üçgen $K_3$ ya da yıldız $K_{1,r}$) **(a)**.
2. **$S(2,5,N)$ indüklenen alt hipergrafları (`PG(2,4)`, `AG(2,5)`):** İki doğru en fazla 1 noktada kesiştiğinden her $S \subseteq [N]$ için $\partial(H[S])$ ve $D(H[S])$ doğrulara göre ayrık ayrışır ve $V(K_5)=0$, $V(K_4)=-4$, $V(K_3)=-1$, $V(K_{\le 2})=0$ değerlerinden
   $$V(H[S]) = -4\,c_4(S) - c_3(S) \le 0$$
   özdeşliği çıkar ($c_k(S)$: $S$ ile $k$ noktada kesişen doğru sayısı) **(a)**. Bu formül `@structured` tarafından 27.737 alt kümede sayısal olarak da doğrulanmıştır **(d)**.
3. **Tam yıldız ve `YE(n)` ($n \ge 4$):** 0 merkezli tam yıldızda $|E| = \binom{n-1}{2}$, $|\partial| = \binom{n}{2}$ ve $D = \binom{[n]\setminus\{0\}}{2}$ (0 içeren çiftler $D$'de değildir) olduğundan $V(S_n) = -(n - 1)$ **(a)**. Buna $\{1, \dots, n-1\}$ içinde $k = \lfloor (n-1)/3 \rfloor$ ayrık eşleme üçlüsü eklendiğinde her eşleme üçlüsü $|E|$'yi $+1$, $|\partial|$'yi $0$, $|D|$'yi $+3$ artırır ($\{0,x\}$ çiftleri), dolayısıyla $V(YE(n)) = -(n - 1) - \lfloor (n - 1)/3 \rfloor$ **(a)**.

---

## 4. Denenen Yaklaşımlar ve Bağımsız Doğrulama

### 4.1. `@climb` — Yüksek Hızlı Yerel Arama (`search/hunt_climb/`) **(d)**

- **Motor:** Derlenmiş C artımsal değerlendirici ([z_engine.c](../search/hunt_climb/z_engine.c)): $O(1)$ bit-maskeli `delta_shadow` ve `delta_D`, $O(|E|)$ tam `delta_viol`; 250.000 rastgele artımsal değişim testi + `tools/verify.py --stats` ile %100 uyuşma.
- **Başlangıçlar (`n = 8..14`):** Boş, küçük rastgele, tam yıldız, `YE(n)`, $K_5$ paketlemeleri (tek/ayrık/1-kesişimli/bozulmuş), $T_{3,3}$/$T_{3,4}$ tohumları, açgözlü en büyük ve kısmi rastgele kaçınan aileler, ayrıca düşük ihlalli olursuz $V > 0$ tohumları (`2K_5` 2-kesişimli, `K_6`, vb.).
- **Algoritmalar ve komşuluklar:** Ceza-salınımlı tavlama benzetimi (SA: 1-ekle/sil, 1-1, 1-2, 2-1, $K_5$-ekle, köşe-bağlantı hamlesi, ağırlık-bozulmalı $(w_\partial, w_D)$ keşif + kesin $(1,1)$ cila, $K_5$-karşıtı basınç ve açgözlü çakışma onarımı), tüm $\binom{n}{3}$ hamleyi tarayan uyarlanabilir cezalı Tabu araması, kesin-kaçınan yinelemeli yerel arama (ILS) ve doğrudan $V(H) \ge 1$ bölgesinde ihlal enküçükleyen SA (`run_min_viol_vpos`).
- **Ölçek ve bulgular:** Toplam **837 iş** (en fazla 2 iş parçacığı, 144,7 sn duvar saati): **548,3 milyon** SA adımı, **200,0 milyon** $V \ge 1$ ihlal-enküçükleme SA adımı, **6,79 milyon** tam-komşuluk Tabu adımı, **20.580** ILS dış yinelemesi.
  - $V \ge 1$ bölgesinde ihlal enküçükleme araması tüm $n = 8..14$ için **`min_viol(V ≥ 1) = 3`** (en düşük $V = 1$'de) tekdüze duvarına çarpmış, hiçbir 0-ihlalli çözüme inememiştir.
  - $K_5$- ve $T_{3,3}$-serbest (bloksuz) taramada (49 iş) tüm $n = 8..14$ için gözlenen en yüksek değer `V = -1` olmuştur (ör. $T_{3,2}$: `E=6, ∂=9, D=4`).

### 4.2. `@structured` — Yapısal Değerlendirme ve Bozulma Taraması (`search/hunt_structured/`) **(d)**

- **Kapsam:** 391 mevcut çalışma alanı dosyası, `PG(2,4)` ve `AG(2,5)` üzerinde 27.737 indüklenen/kırpılmış alt küme (`n = 8..24`), tam/kısmi yıldızlar, `YE(n)`, Lemma 5 paketlemeleri, Hilton–Milner (`V ≤ -14`), 2/3-çoğunluk (`V ≤ -5`), Fano $F_7$ (`V = -7`), `STS(9)` (`-12`), `STS(13)` (`-26`), `Z_n`-döngüsel kesin arama ve `BB ↔ AB` 2-köşeli yapıştırmalar.
- **Bozulma taraması:** $n = 8..14$ üzerinde 110 çeşitli tohum + 18 çekirdek tohumda toplam **6.502.107** komşuluk değerlendirmesi (tüketici 1-sil, 1-ekle, 1-1 değişim; tüketici/seçili 2-sil, 2-ekle, 1-sil+2-ekle, 2-sil+1-ekle, 2-2 değişim; 3-köprü-kenar ekleme; açgözlü $D$-azaltıcı silme ve yık-kur sarsıntıları).
- **Bulgu:** $V = 0$ tohumlarının yapıştırma-dışı her komşusu kesin biçimde $V \le -1$'e düşmüştür ($n = 9, 10$'da $2K_5$ için $V \le -2$); $V > 0$ veren tek bir aile çıkmamıştır.

### 4.3. `@exact` — `n ≤ 8` Kesin ILP ve `n = 9` Sondajı (`search/hunt_exact/`) **(d)**

- `audit_ilp.api.solve_zhang(n, 1, 1)` fonksiyonunun $n = 3..7$ için `OPTIMAL obj = 0` döndürdüğü doğrulandı (toplam 2,2 sn); `ledger/LOGBOOK.md` kayıtlarıyla ($Z(5..8) = 0$) tam uyumlu.
- `exact_ilp.py` ve `enum_full_support.py` ile $n = 3..8$ için tüm boş olmayan $V \ge 0$ sınıfları tam sayıldı (§2.3), $n = 3..6$ tam kaba kuvvetle ve $n = 7, 8$ yalın modelle çapraz doğrulandı (tüm komutlar $< 5$ dk).
- **`n = 9` sondajı:** $2K_5$ (1-kesişimli, `E = 20, V = 0`) çevresinde tüketici komşuluk taraması (`+1`: 16 kaçınan, en iyi `V = -5`; `-1`: `V = -2`; `1-1`: 368 kaçınan, en iyi `V = -4`; `+2`: 72 kaçınan, en iyi `V = -8`). `n = 9, |E| ≥ 21, V ≥ 0` kesin ILP sorgusu (`G_{6..9}`, 2 iş parçacığı, 240 sn sınır): **zaman aşımı** (`85.912` düğüm, olurlu çözüm yok → **durum bilinmiyor**).

### 4.4. `@verifier` — İki Yoldan Bağımsız Doğrulama (`search/hunt_verifier/`, Gemini 4 Carbon) **(d)**

- `PROBLEM.md` §§1, 8 tanımından `tools/verify.py`'yi **hiç içe aktarmadan** yazılmış bağımsız çekirdek doğrulayıcı ([indep_check.py](../search/hunt_verifier/indep_check.py)) + dış `./py tools/verify.py --stats` karşılaştırması ([dual_verify.py](../search/hunt_verifier/dual_verify.py)) + bağımsız izomorfizm denetleyicisi ([iso_check.py](../search/hunt_verifier/iso_check.py)):
  - `witnesses/` (`32/32`): 0 hata, 0 uyuşmazlık, en büyük `V = 0`.
  - `@structured` (`41/41`): 0 hata, 0 uyuşmazlık, 0 izomorfizm kopyası, `39` adet $V = 0$ + `2` adet `n=8` tam destekli $V = -1$ doğrulandı.
  - `@climb` (`159/159`): 0 hata, 0 uyuşmazlık, `131/131` $V = 0$ sınıfında 0 izomorfizm kopyası.
  - `@exact` (`17/17`): 0 hata, 0 uyuşmazlık, 0 izomorfizm kopyası; ayrıca $n = 3..6$ bağımsız bit-düzeyi kaba kuvvetle yeniden sayıldı ve `exact_ilp.py` satır satır denetlenerek `[HMY26]`/`[Z26]` kullanılmadığı doğrulandı.
- Korunan klasörler (`tools/`, `docs/`, `ledger/`, `lineA_ilp/`, `audit_ilp/`, mevcut `witnesses/`) değiştirilmemiştir.

---

WALL: no counterexample found for n = 8..14; max V = 0 across certified n <= 8, structured perturbations (6.50M evals), and local search (755M+ steps); all 146 discovered active_n <= 14 equality classes decompose into {K_5, T_{3,3}, T_{3,4}} gluings
