# ADIM E1 — Ekstremal Ailelerin ve Tanıkların Yapı Analizi

Bu rapor, Erdős #643 ($t = 3$) problemi için mevcut **KESİN** değerler ($g_3(3)=1$, $g_3(4)=4$, $g_3(5)=10$, $g_3(6)=11$, $g_3(7)=17$, $g_3(8)=23$, $g_3(9)=30$), DRAT sertifikalı sınıflandırma listeleri (`structure/extremal_n7.json`, `structure/extremal_n8.json`), kayıt defteri (`ledger/LOGBOOK.md`) ve `witnesses/` altındaki 32 doğrulanmış tanık ailesi üzerinde yürütülen yapısal analizi sunar. Çalışma alanında `structure/extremal_n6.json`, `reports/H1_search.md` ve `reports/H2_hunt.md` dosyaları bulunmamaktadır; analiz `structure/analyze_families.py` ve `structure/test_conjectures.py` betikleriyle üretilen tam değişmez tablolarına (`structure/extracted_invariants.json`, `structure/conjecture_tests.json`) dayanır.

**Etiket anahtarı (`PROBLEM.md` §6, `AGENTS.md` §5):** `(a)` elementer ve tam ispatlı · `(b)` adı verilen teoreme dayalı · `(c)` makul ama doğrulanmamış · `(d)` yalnızca hesaplamalı (DRAT sertifikalı ya da çözücü/betik taraması).

---

## 1. Ekstremal Ailelerin ve Tanıkların Yapısal Değişmezleri

Her $3$-düzgün kaçınan aile $F \subseteq \binom{[n]}{3}$ için aşağıdaki nicelikler hesaplanmıştır (`structure/analyze_families.py`):
- Kenar sayısı $|E(F)|$ ve yıldız+eşleme alt sınırı $\mathrm{YE}(n) = \binom{n-1}{2} + \lfloor (n-1)/3 \rfloor$ (`PROBLEM.md` §3a) `(a)`.
- Azalan sıralı derece dizisi $(\deg_F(v_0), \dots, \deg_F(v_{n-1}))$ ve her $v \in [n]$ köşesi için $[n] \setminus \{v\}$ üzerindeki **bağlantı çizgesi** $L_F(v) := \{ \{u, w\} : \{v, u, w\} \in F \}$ (bileşen yapısı ve üçgen sayısı `tri`). $s$ köşeli, $m_2$ kenarlı ve azalan derece dizisi $d$ olan bağlı basit çizgeler standart bir sınıf ($K_s$, $K_s - e$, $K_{1,s-1}$, $P_s$, $C_s$) değilse $G(s, m_2; d)$ ile gösterilmiştir.
- Otomorfizm grubu mertebesi $|\mathrm{Aut}(F)|$: 1-WL renk inceltmesi ve yörünge-sabitleyici (orbit-stabilizer) zinciriyle tam olarak hesaplanmıştır `(d)` (`n = 7, 8` için `extremal_n*.json` içindeki `aut` alanlarıyla birebir uyuşur).
- Gölge $|\partial F|$, ortak komşuluk kümesi $|D(F)|$ ve $V(F) := 2|E(F)| - |\partial F| - |D(F)|$ (`PROBLEM.md` §8; `tools/verify.py:zhang_stats` ile çapraz doğrulanmıştır) `(d)`.
- **Tam yıldız** varlığı ($\exists v \in [n] : \deg_F(v) = \binom{n-1}{2}$) ve **Lemma 6 uygulanabilirliği**: `PROBLEM.md` §4'teki Lemma 6 açıkça $n \ge 6$ hipotezini gerektirir `(a)`; $n \in \{3, 4, 5\}$ için tam yıldız bulunsa da Lemma 6 uygulanmaz ($n = 5$ için $|K_5^{(3)}| = 10 > 7 = \mathrm{YE}(5)$ ve yıldız dışı kenarlar ikişer ikişer kesişir `(a)`).

### 1.1. Kapalı Biçimli Değişmez Formülleri (Elementer)

Tablolardaki tüm sayısal örüntüleri açıklayan üç elementer özdeşlik aşağıda ispatlanmıştır:

**Özellik 1.1 ($\mathrm{YE}(n)$ değişmezleri) `(a)`.** $n \ge 6$, $k := \lfloor (n-1)/3 \rfloor$ ve $r := (n - 1) - 3k \in \{0, 1, 2\}$ olsun. Yıldız merkezi $0$ olan $\mathrm{YE}(n)$ ailesi için:
1. Derece dizisi $\big(\binom{n-1}{2},\, \underbrace{n-1, \dots, n-1}_{3k},\, \underbrace{n-2, \dots, n-2}_{r}\big)$ biçimindedir; $L(0) \cong K_{n-1}$, eşlemedeki $3k$ köşe için $L(v) \cong G(n-1, n-1; [n-2, 2, 2, 1^{n-4}])$ ($\mathrm{tri}=1$; $0$ merkezli $K_{1,n-2}$ yıldızına bir eşleme kenarının eklenmesi) ve boşta kalan $r$ köşe için $L(v) \cong K_{1,n-2}$ ($\mathrm{tri}=0$) olur.
2. $|\mathrm{Aut}(\mathrm{YE}(n))| = k! \cdot 6^k \cdot r!$ ($0$ tek maksimum dereceli köşe olduğundan sabitlenir; $k$ ayrık üçlü kendi arasında $k!$, her üçlünün içi $3!=6$ ve eşleşmeyen $r$ köşe $r!$ biçimde permüte edilir).
3. $|\partial(\mathrm{YE}(n))| = \binom{n}{2}$, $|D(\mathrm{YE}(n))| = \binom{n}{2} - r$ ve
   $$V(\mathrm{YE}(n)) = -(4k + r) = -\left(n - 1 + \left\lfloor \frac{n-1}{3} \right\rfloor\right) < 0.$$
   *İspat:* Yıldız kenarları $\{0, x, y\}$ tüm $\binom{n}{2}$ çifti örter. $[n]\setminus\{0\}$ içindeki her $\{x, y\}$ çifti, $n \ge 5$ olduğundan $z \notin \{0, x, y\}$ seçilerek $\{x, 0, z\}, \{y, 0, z\}$ üzerinden $D$'ye girer. $\{0, x\}$ çiftinin $D$'ye girmesi ise $\{x, a, b\} \in \mathrm{YE}(n)$ ($0 \notin \{a, b\}$) koşuluna, yani $x$'in eşleme tarafından örtülmesine denktir; tam $r$ köşe açıkta kaldığından $|D| = \binom{n}{2} - r$ ve $V = 2\binom{n-1}{2} + 2k - 2\binom{n}{2} + r = -2(3k+r) + 2k + r = -(4k+r)$ elde edilir. $\blacksquare$

**Özellik 1.2 (Eksik yıldız + 2-yapraklı ayçiçeği ailesi $\mathrm{SF}(n)$) `(a)`.** $n = 3m \ge 6$ için $0$ merkezli yıldızdan tek bir $\{0, a, b\}$ kenarı silinip $[n]\setminus\{0\}$ üzerine 2-yapraklı ayçiçeği $\{\{u, a, b\}, \{u, c, d\}\}$ ($5$ farklı köşe) ve kalan $n - 6$ köşe üzerine $(n-6)/3$ ayrık üçlüden oluşan $M$ eşlemesi eklendiğinde elde edilen $\mathrm{SF}(n)$ ailesi kaçınandır ve $|\mathrm{SF}(n)| = \binom{n-1}{2} - 1 + 2 + \frac{n-6}{3} = \mathrm{YE}(n)$ kenarlıdır. $n = 3m \ge 9$ için:
- Derece dizisi $\big(\binom{n-1}{2}-1,\, n,\, \underbrace{n-1, \dots, n-1}_{n-4},\, n-2,\, n-2\big)$, tam yıldız **yoktur** ($\Delta = \binom{n-1}{2} - 1$), Lemma 6 **uygulanmaz**.
- $|\mathrm{Aut}(\mathrm{SF}(n))| = 4 \cdot \left(\frac{n-6}{3}\right)! \cdot 6^{(n-6)/3}$ ($0$ ve tek derece-$n$ köşesi $u$ sabitlenir; $\{a,b\}$ ve $\{c,d\}$ ikişer yolla, $(n-6)/3$ eşleme kenarı kendi içinde permüte edilir).
- $|\partial(\mathrm{SF}(n))| = \binom{n}{2}$, $|D(\mathrm{SF}(n))| = \binom{n}{2}$ ve $V(\mathrm{SF}(n)) = -\frac{4n}{3} = V(\mathrm{YE}(n)) - 2$.
*Kaçınma ispatı:* $0$'ı içermeyen kenarlar kümesi $F_0 = \{\{u,a,b\}, \{u,c,d\}\} \cup M$ içinde kesişen tek çift $\{u,a,b\}$ ile $\{u,c,d\}$'dir. İki kenarı da $F_0$'da olan ayrık bir çiftin birleşimi $0$'ı içermez ve en az bir $M$ kenarı içerir; $M$ kenarları diğer tüm $F_0$ kenarlarından ayrık olduğundan aynı birleşimi veren ikinci bir ayrık çift yoktur. Bir yıldız kenarı $\{0, p, q\}$ ($\{p,q\} \ne \{a,b\}$) ile bir $E \in F_0$ kenarının birleşimi $U$ ise $|U \setminus \{0\}| = 5$ sağlar; aynı $U$ birleşimini veren farklı bir çift ancak $U \setminus \{0\}$ içinde $F_0$'a ait ikinci bir $E' \ne E$ kenarı varsa oluşabilir. $5$ elemanlı kümede iki üçlü kesişmek zorunda olduğundan $\{E, E'\} = \{\{u,a,b\}, \{u,c,d\}\}$ ve $U = \{0, u, a, b, c, d\}$ olur; ancak ikinci ayrılış olan $\{u, c, d\} \cup \{0, a, b\}$ ailesi $\{0, a, b\} \notin \mathrm{SF}(n)$ nedeniyle tam seçilmemiştir. $\blacksquare$

**Özellik 1.3 (Lemma 5 blok birleşimlerinde $V(F)$ toplamsallığı) `(a)`.** $B_1, \dots, B_r \subseteq [n]$ blokları $i \ne j$ için $|B_i \cap B_j| \le 1$ koşulunu sağlasın ve her $F_i \subseteq \binom{B_i}{3}$ kaçınan olsun (`PROBLEM.md` Lemma 5). O zaman $F = \bigcup_{i=1}^r F_i$ için $|E(F)| = \sum_i |E(F_i)|$, $|\partial F| = \sum_i |\partial F_i|$, $|D(F)| = \sum_i |D(F_i)|$ ve $V(F) = \sum_{i=1}^r V(F_i)$ eşitlikleri sağlanır.
*İspat:* İki farklı blok en fazla bir köşe paylaştığından hiçbir 2-elemanlı çift birden fazla $B_i$ içinde kalamaz; dolayısıyla $\partial F_i$ kümeleri ikişer ikişer ayrıktır. $\{x, y\} \in D(F)$ ise $\{x, p, q\}, \{y, p, q\} \in F$ olacak biçimde $\{p, q\}$ vardır; bu iki kenar $2$ ortak köşe ($\{p, q\}$) paylaştığından aynı $F_i$ bloğuna aittir, yani $\{x, y\} \in D(F_i)$ ve $D(F_i)$ kümeleri de ikişer ikişer ayrıktır. $\blacksquare$

### 1.2. Küçük $n$ Ekstremal Aileler Tablosu ($n = 3, 4, 5$ ve $n = 7, 8, 9$)

`n = 3, 4, 5` için tek ekstremal aile tam hiperçizge $K_n^{(3)}$'tür `(a)`. `n = 7` ve `n = 8` için DRAT sertifikalı sınıflandırma (`structure/extremal_n7.json`, `structure/extremal_n8.json`, `ledger/evidence/B_sat-classify_n{7,8}_*.json`) tam 1 izomorfizm sınıfı olduğunu belgeler `(d)`. `n = 9` için $g_3(9) = 30$ değeri `ledger/` altında **KESİN**dir (`A_ilp-exists_n9_m31` ve `B_ilp-exists_n9_m31`) `(d)`; tam sınıflandırma dosyası (`extremal_n9.json`) henüz mevcut olmamakla birlikte `witnesses/` içinde izomorf olmayan **iki** ekstremal ($30$ kenarlı) sınıf doğrulanmıştır (`t3_n9_construction.json` ve `t3_n9_agent_30.json`) `(a)` + `(d)`.

| $n$ | Sınıf / Kaynak | $|E|$ | Derece dizisi | Bağlantı çizgeleri $L_F(v)$ (köşe sayısı $\times$ yapı, $\mathrm{tri}$) | $|\mathrm{Aut}|$ | $|\partial|$ | $|D|$ | $V$ | Tam yıldız | Lemma 6 | Etiket |
|---:|---|---:|---|---|---:|---:|---:|---:|:---:|:---:|:---:|
| 3 | $K_3^{(3)}$ (tek) | 1 | `[1,1,1]` | $3 \times K_2$ ($\mathrm{tri}=0$) | 6 | 3 | 0 | $-1$ | Evet | Hayır ($n<6$) | `(a)` |
| 4 | $K_4^{(3)}$ (tek) | 4 | `[3,3,3,3]` | $4 \times K_3$ ($\mathrm{tri}=1$) | 24 | 6 | 6 | $-4$ | Evet | Hayır ($n<6$) | `(a)` |
| 5 | $K_5^{(3)}$ (tek) | 10 | `[6,6,6,6,6]` | $5 \times K_4$ ($\mathrm{tri}=4$) | 120 | 10 | 10 | $0$ | Evet | Hayır ($n<6$) | `(a)` |
| 7 | `extremal_n7.json` #1 (tek) | 17 | `[15,6,6,6,6,6,6]` | $1 \times K_6$ ($\mathrm{tri}=20$); $6 \times G(6,6;[5,2,2,1^3])$ ($\mathrm{tri}=1$) | 72 | 21 | 21 | $-8$ | Evet | Evet | `(d)` DRAT |
| 8 | `extremal_n8.json` #1 (tek) | 23 | `[21,7,7,7,7,7,7,6]` | $1 \times K_7$ ($\mathrm{tri}=35$); $6 \times G(7,7;[6,2,2,1^4])$ ($\mathrm{tri}=1$); $1 \times K_{1,6}$ ($\mathrm{tri}=0$) | 72 | 28 | 27 | $-9$ | Evet | Evet | `(d)` DRAT |
| 9 | `t3_n9_construction` ($\mathrm{YE}(9)$) | 30 | `[28,8,8,8,8,8,8,7,7]` | $1 \times K_8$ ($\mathrm{tri}=56$); $6 \times G(8,8;[7,2,2,1^5])$ ($\mathrm{tri}=1$); $2 \times K_{1,7}$ ($\mathrm{tri}=0$) | 144 | 36 | 34 | $-10$ | Evet | Evet | `(d)` + `(a)` |
| 9 | `t3_n9_agent_30` ($\mathrm{SF}(9)$) | 30 | `[27,9,8,8,8,8,8,7,7]` | $1 \times (K_8 - e)$ ($\mathrm{tri}=50$); $1 \times G(8,9;[7,2^4,1^3])$ ($\mathrm{tri}=2$); $5 \times G(8,8;[7,2^2,1^5])$ ($\mathrm{tri}=1$); $2 \times G(8,7;[6,2,1^6])$ ($\mathrm{tri}=0$) | 24 | 36 | 36 | $-12$ | Hayır | Hayır | `(d)` + `(a)` |

`witnesses/t3_n7_A_17.json`, `t3_n7_B_17.json`, `t3_n7_construction.json` ailelerinin üçü de `extremal_n7.json` #1 sınıfına; `t3_n8_A_23.json`, `t3_n8_B_23.json`, `t3_n8_construction.json` ailelerinin üçü de `extremal_n8.json` #1 sınıfına izomorftur `(d)`.

### 1.3. $n = 6$ ($g_3(6) = 11$) Ekstremal Ailelerinin Tam Sınıflandırması

Çalışma alanında `structure/extremal_n6.json` dosyası yoktur. Bununla birlikte $\binom{20}{11} = 167.960$ alt kümenin tamamı `structure/analyze_families.py` ile taranmış ve `PROBLEM.md` §1–2'deki tümleyen çift yapısıyla çapraz doğrulanmıştır: $[6]$ üzerinde tam $10 \cdot 2^9 = 5.120$ etiketli 11-kenarlı kaçınan aile vardır `(a)` ve bunlar $S_6$ ($6! = 720$) etkisi altında yörünge toplamı $\sum (720 / |\mathrm{Aut}(F)|) = 5.120$ olacak biçimde **18 izomorfizm sınıfına** ayrılır `(d)` (tüm temsilci kenar listeleri `structure/extracted_invariants.json` içindedir):

| Sınıf | Derece dizisi | $|\mathrm{Aut}|$ | Yörünge | $|\partial|$ | $|D|$ | $V$ | Tam yıldız / L6 | Köşe bağlantı çizgeleri $L_F(v)$ özeti |
|---:|---|---:|---:|---:|---:|---:|:---:|---|
| #01 | `[10,5,5,5,4,4]` | 12 | 60 | 15 | 13 | $-6$ | Evet / Evet | $1\times K_5$; $3\times G(5,5;[4,2,2,1,1])$; $2\times K_{1,4}$ (`YE(6)`) |
| #02 | `[9,6,6,5,4,3]` | 2 | 360 | 14 | 14 | $-6$ | Hayır / Hayır | $1\times(K_5-e)$; $2\times G(5,6;[4,3,2,2,1])$; $1\times G(5,5;[4,2,2,1,1])$; $1\times(G(4,4;[3,2,2,1])+K_1)$; $1\times(K_{1,3}+K_1)$ |
| #03 | `[9,6,5,5,4,4]` | 4 | 180 | 15 | 15 | $-8$ | Hayır / Hayır | $1\times(K_5-e)$; $1\times G(5,6;[4,2,2,2,2])$; $2\times G(5,5;[4,2,2,1,1])$; $2\times G(5,4;[3,2,1,1,1])$ (`SF(6)`) |
| #04 | `[8,7,7,4,4,3]` | 4 | 180 | 13 | 15 | $-6$ | Hayır / Hayır | $1\times G(5,8;[4,4,3,3,2])$; $2\times G(5,7;[4,4,2,2,2])$; $2\times(G(4,4;[3,2,2,1])+K_1)$; $1\times(K_3+2K_1)$ |
| #05 | `[8,7,6,5,5,2]` | 2 | 360 | 13 | 14 | $-5$ | Hayır / Hayır | $1\times G(5,8;[4,4,3,3,2])$; $1\times G(5,7;[4,3,3,3,1])$; $1\times G(5,6;[4,3,2,2,1])$; $2\times(K_4-e+K_1)$; $1\times(K_{1,2}+2K_1)$ |
| #06 | `[8,7,6,5,4,3]` | 1 | 720 | 14 | 15 | $-7$ | Hayır / Hayır | $G(5,8;[4,4,3,3,2])$; $G(5,7;[4,3,3,2,2])$; $G(5,6;[4,3,2,2,1])$; $G(5,5;[3,3,2,1,1])$; $G(4,4;[3,2,2,1])+K_1$; $P_4+K_1$ |
| #07 | `[8,7,5,5,4,4]` | 2 | 360 | 15 | 15 | $-8$ | Hayır / Hayır | $1\times G(5,8;[4,3,3,3,3])$; $1\times G(5,7;[4,3,3,2,2])$; $2\times G(5,5;[3,3,2,1,1])$; $2\times G(5,4;[3,2,1,1,1])$ |
| #08 | `[8,6,6,5,5,3]` | 4 | 180 | 15 | 15 | $-8$ | Hayır / Hayır | $1\times G(5,8;[4,4,3,3,2])$; $2\times G(5,6;[4,3,2,2,1])$; $2\times G(5,5;[3,2,2,2,1])$; $1\times(K_{1,2}+K_2)$ |
| #09 | `[8,6,5,5,5,4]` | 2 | 360 | 15 | 14 | $-7$ | Hayır / Hayır | $1\times G(5,8;[4,3^4])$; $1\times G(5,6;[4,2^4])$; $1\times G(5,5;[3,2^3,1],\mathrm{tri}=1)$; $2\times G(5,5;[3,2^3,1],\mathrm{tri}=0)$; $1\times G(5,4;[3,2,1^3])$ |
| #10 | `[7,7,7,4,4,4]` | 36 | 20 | 15 | 15 | $-8$ | Hayır / Hayır | $3\times G(5,7;[4,4,2,2,2])$; $3\times(K_3+K_2)$ |
| #11 | `[7,7,6,6,6,1]` | 12 | 60 | 12 | 13 | $-3$ | Hayır / Hayır | $2\times G(5,7;[4,3,3,3,1])$; $3\times(K_4+K_1)$; $1\times(K_2+3K_1)$ ($K_5^{(3)} + 1$ kenar) |
| #12 | `[7,7,6,6,5,2]` | 4 | 180 | 14 | 15 | $-7$ | Hayır / Hayır | $2\times G(5,7;[4,3,3,3,1])$; $2\times G(5,6;[3,3,3,2,1])$; $1\times(K_4-e+K_1)$; $1\times(2K_2+K_1)$ |
| #13 | `[7,7,6,6,4,3]` | 2 | 360 | 14 | 15 | $-7$ | Hayır / Hayır | $2\times G(5,7;[4,3,3,2,2])$; $2\times G(5,6;[3,3,3,2,1])$; $1\times(C_4+K_1)$; $1\times(P_4+K_1)$ |
| #14 | `[7,7,6,5,4,4]` | 2 | 360 | 15 | 15 | $-8$ | Hayır / Hayır | $2\times G(5,7;[4,3,3,2,2])$; $1\times G(5,6;[3,3,2,2,2])$; $1\times G(5,5;[3,3,2,1,1])$; $2\times P_5$ |
| #15 | `[7,6,6,6,5,3]` | 2 | 360 | 15 | 14 | $-7$ | Hayır / Hayır | $1\times G(5,7;[3,3,3,3,2])$; $3\times G(5,6;[3,3,3,2,1])$; $1\times G(5,5;[3,2,2,2,1])$; $1\times(K_{1,2}+K_2)$ |
| #16 | `[7,6,6,5,5,4]` | 4 | 180 | 15 | 11 | $-4$ | Hayır / Hayır | $1\times G(5,7;[3^4,2])$; $2\times G(5,6;[3^2,2^3],\mathrm{tri}=0)$; $2\times G(5,5;[3,2^3,1],\mathrm{tri}=1)$; $1\times(K_3+K_2)$ |
| #17 | `[7,6,6,5,5,4]` | 1 | 720 | 15 | 13 | $-6$ | Hayır / Hayır | $1\times G(5,7;[3^4,2])$; $2\times G(5,6;[3^2,2^3],\mathrm{tri}=1)$; $1\times G(5,5;\mathrm{tri}=1)$; $1\times G(5,5;\mathrm{tri}=0)$; $1\times P_5$ |
| #18 | `[6,6,6,5,5,5]` | 6 | 120 | 15 | 15 | $-8$ | Hayır / Hayır | $3\times G(5,6;[3,3,2,2,2],\mathrm{tri}=1)$; $3\times C_5$ ($\mathrm{tri}=0$) |

*(Not: Tabloda etiket sütunu tüm satırlar için betikle tam sayım `(d)` olup #01'in $\mathrm{YE}(6)$, #03'ün $\mathrm{SF}(6)$ ve #11'in $K_5^{(3)}+e$ olarak kaçınması ayrıca `(a)` düzeyindedir.)*

### 1.4. `witnesses/` Altındaki Büyük $n$ Tanık Ailelerinin Özeti ($n = 6 \dots 25$)

`witnesses/` altındaki 32 dosyanın tamamı üç yapısal sınıfa ayrılmaktadır `(d)`:
1. **Standart yıldız+eşleme tanıkları (`t3_n{6..25}_construction.json`, ayrıca `n=7,8` için `A` ve `B` tanıkları; 24 dosya):** Tamamı Özellik 1.1'deki formülleri sağlar `(a)` + `(d)`: $|E| = \mathrm{YE}(n)$, $\Delta = \binom{n-1}{2}$ (tam yıldız var, Lemma 6 uygulanır), $|\partial| = \binom{n}{2}$, $|D| = \binom{n}{2} - r$ ve $V = -(4k + r) \in [-32, -6]$.
2. **Yıldız-dışı `YE(n)` tanıkları (`n = 9, 12, 15, 18`; 4 dosya):** Tamamı Özellik 1.2'deki $\mathrm{SF}(n)$ yapısına izomorftur `(a)` + `(d)`:

| Dosya | $n$ | $|E| = \mathrm{YE}(n)$ | Derece dizisi | Bağlantı çizgeleri $L_F(v)$ | $|\mathrm{Aut}|$ | $|\partial|$ | $|D|$ | $V$ | Yıldız / L6 |
|---|---:|---:|---|---|---:|---:|---:|---:|:---:|
| `t3_n9_agent_30.json` | 9 | 30 | `[27,9,8^5,7^2]` | $K_8-e$; $G(8,9)$; $5\times G(8,8)$; $2\times G(8,7)$ | 24 | 36 | 36 | $-12$ | Hayır / Hayır |
| `t3_n12_agent_58.json` | 12 | 58 | `[54,12,11^8,10^2]` | $K_{11}-e$; $G(11,12)$; $8\times G(11,11)$; $2\times G(11,10)$ | 288 | 66 | 66 | $-16$ | Hayır / Hayır |
| `t3_n15_agent_95.json` | 15 | 95 | `[90,15,14^{11},13^2]` | $K_{14}-e$; $G(14,15)$; $11\times G(14,14)$; $2\times G(14,13)$ | 5.184 | 105 | 105 | $-20$ | Hayır / Hayır |
| `t3_n18_agent_141.json` | 18 | 141 | `[135,18,17^{14},16^2]` | $K_{17}-e$; $G(17,18)$; $14\times G(17,17)$; $2\times G(17,16)$ | 124.416 | 153 | 153 | $-24$ | Hayır / Hayır |

3. **Tasarım / Steiner tanıkları (`n = 20, 21, 24, 25`; 4 dosya — $\mathrm{YE}(n)$'yi aşanlar):** Tamamı köşe-geçişli (düzenli) olup Özellik 1.3 ile tam uyum içindedir `(a)` + `(d)`:

| Dosya | Yapı | $n$ | $|E|$ | $\mathrm{YE}(n)$ | Fark | Derece dizisi | Her köşede $L_F(v)$ | $|\mathrm{Aut}|$ | $|\partial|$ | $|D|$ | $V$ | Yıldız / L6 |
|---|---|---:|---:|---:|---:|---|---|---:|---:|---:|---:|:---:|
| `t3_n20_construction_180.json` | $\mathrm{PG}(2,4) - 1$ nokta | 20 | 180 | 177 | $+3$ | $[27^{20}]$ | $4 K_4 + K_3$ ($\mathrm{tri}=17$) | 5.760 | 190 | 190 | $-20$ | Hayır / Hayır |
| `t3_n21_construction_210.json` | $\mathrm{PG}(2,4)$ (`[F84]`) | 21 | 210 | 196 | $+14$ | $[30^{21}]$ | $5 K_4$ ($\mathrm{tri}=20$) | 120.960 | 210 | 210 | $0$ | Hayır / Hayır |
| `t3_n24_construction_264.json` | $\mathrm{AG}(2,5) - 1$ nokta | 24 | 264 | 260 | $+4$ | $[33^{24}]$ | $5 K_4 + K_3$ ($\mathrm{tri}=21$) | 480 | 276 | 276 | $-24$ | Hayır / Hayır |
| `t3_n25_construction_300.json` | $\mathrm{AG}(2,5)$ (`[F84]`) | 25 | 300 | 284 | $+16$ | $[36^{25}]$ | $6 K_4$ ($\mathrm{tri}=24$) | 12.000 | 300 | 300 | $0$ | Hayır / Hayır |

Burada $|\mathrm{Aut}(\mathrm{PG}(2,4))| = |\mathrm{P\Gamma L}(3,4)| = 120.960$, tek nokta silinmiş halinde nokta sabitleyicisi $120.960 / 21 = 5.760$; $|\mathrm{Aut}(\mathrm{AG}(2,5))| = |\mathrm{AGL}(2,5)| = 25 \cdot 480 = 12.000$ ve nokta sabitleyicisi $|\mathrm{GL}(2,5)| = 480$ değerleriyle tam örtüşmektedir `(a)` + `(d)`.

---

## 2. $n = 6$'daki Çokluğun, $n = 7, 8$'deki Tekliğin ve $n = 9$'daki Yeniden Bölünmenin Nedenleri

Veri, ekstremal sınıf sayısının $|I(6)| = 18 \to |I(7)| = 1 \to |I(8)| = 1 \to |I(9)| \ge 2$ şeklinde değiştiğini göstermektedir `(d)`. Bu davranış birbirini tamamlayan iki kesin mekanizmadan kaynaklanır:

### 2.1. $n = 6$'da Neden Çok Sayıda Ekstremal Sınıf Vardır? (Bağımsız Tümleyen Anahtarlar) `(a)`

$[6]$ kümesinde **yalnızca tek bir** 6-elemanlı alt küme vardır ($\binom{6}{6} = 1$). $[6]$'nın 20 üçlüsü, $T_i \cup \overline{T_i} = [6]$ biçiminde **10 ayrık tümleyen çifte** ayrılır. İki üçlü ancak birbirinin tümleyeniyse ayrıktır; dolayısıyla $F \subseteq \binom{[6]}{3}$ ailesinin kaçınması ve $|F| = 11$ olması **ancak ve ancak**:
1. 10 tümleyen çiftten **tam birinin** her iki üçlüsünün de $F$'ye alınması ($10$ seçim) ve
2. Kalan **9 tümleyen çiftin** her birinden **birbirinden tamamen bağımsız olarak** tam birer üçlü seçilmesi ($2^9 = 512$ seçim)
ile gerçekleşir `(a)`. $7$'nci bir köşe bulunmadığı için herhangi bir $i \in \{1, \dots, 9\}$ çiftinde $T_i$ yerine $\overline{T_i}$ seçmek başka hiçbir 6-küme kısıtını tetiklemez. Bu serbestlik $10 \cdot 2^9 = 5.120$ etiketli aile üretir; $|S_6| = 720$ olduğundan yörünge-sabitleyici teoremi gereği bilgisayar kullanmadan bile en az $\lceil 5120 / 720 \rceil = 8$ izomorf olmayan sınıf bulunmak zorundadır `(a)` (tam sayım: **18 sınıf** `(d)`). Ayrıca Lemma 4, $n = 6$'da yalnızca $\deg(v) \ge 11 - g_3(5) = 1$ sınırını zorladığından `(a)`, $K_5^{(3)} + 1$ kenar (`#11`, $\min\deg = 1$) veya neredeyse düzenli `[6,6,6,5,5,5]` (`#18`, $\Delta = 6$) gibi yıldızdan çok uzak yapılar da aynı $11$ kenar sayısına ulaşır. Yalnızca `#01` sınıfı ($60 / 5120 \approx \%1{,}17$) tam yıldız içerir `(d)`.

### 2.2. $n = 7$ ve $n = 8$'de Neden Tek Sınıf Kalır ve $n = 9$'da Neden Teklik Bozulur?

$n \ge 7$ olduğunda iki eşzamanlı etki devreye girer:

1. **6-küme kısıtlarının kenetlenmesi ve minimum derece sıçraması:** Altı-elemanlı alt küme sayısı $\binom{6}{6}=1$'den $\binom{7}{6}=7$'ye ve $\binom{8}{6}=28$'e çıkar; her 3-kenar artık birden fazla 6-kümenin içinde yer alır. Eşzamanlı olarak Lemma 4 (`PROBLEM.md` §4), $n = 7, m = 17$ için $\deg(v) \ge 17 - 11 = 6$ ve $n = 8, m = 23$ için $\deg(v) \ge 23 - 17 = 6$ zorunluluğunu getirir `(a)`. Böylece $n = 6$'daki $K_5^{(3)} + 1$ kenar gibi düşük minimum dereceli blok uzantıları elenir; orta ve düşük dereceli ($\Delta \le \binom{n-1}{2} - 2$) hiçbir ailenin $n = 7$'de $17$, $n = 8$'de $23$ kenara ulaşamadığı DRAT sınıflandırmasıyla sertifikalanmıştır `(d)`.
2. **Yıldız komşuluğunda mod-3 kalıntı mekanizması (tam ispatlı):** Tam yıldız ($\Delta = \binom{n-1}{2}$) durumunda Lemma 6, yıldız dışı kenarların $[n]\setminus\{0\}$ üzerinde ayrık bir eşleme olmasını zorlar; $\lfloor (n-1)/3 \rfloor$ büyüklüğündeki eşleme köşe adlandırması altında tek izomorfizm sınıfı ($\mathrm{YE}(n)$) üretir `(a)`. Yıldızdan **tek bir kenar** eksiltildiğinde ($\Delta = \binom{n-1}{2} - 1$) ise aşağıdaki önerme $n \equiv 1, 2 \pmod 3$ ($n = 7, 8$) ile $n \equiv 0 \pmod 3$ ($n = 9, 12, \dots$) arasındaki ayrımı tam olarak belirler:

**Önerme 2.1 ($\Delta = \binom{n-1}{2} - 1$ için kesin sınır ve eşitlik yapısı) `(a)`.** $n \ge 7$ ve $F \subseteq \binom{[n]}{3}$ kaçınan bir aile olsun. Bir $v \in [n]$ köşesi için $\deg_F(v) = \binom{n-1}{2} - 1$ ise:
$$|F| \le \binom{n-1}{2} + \left\lfloor \frac{n-3}{3} \right\rfloor = \begin{cases} \mathrm{YE}(n) - 1 & \text{eğer } n \equiv 1, 2 \pmod{3}, \\ \mathrm{YE}(n) & \text{eğer } n \equiv 0 \pmod{3}. \end{cases}$$
Üstelik $n \equiv 0 \pmod 3$ ($n \ge 9$) iken $|F| = \mathrm{YE}(n)$ eşitliği **ancak ve ancak** $F \cong \mathrm{SF}(n)$ (Özellik 1.2) ise sağlanır.

*İspat `(a)`:* $v = 0$ ve $L_F(0)$ içinde eksik olan tek çift $\{a, b\} \subseteq [n]\setminus\{0\}$ olsun; $F_0 := \{e \in F : 0 \notin e\}$ yazalım.
- **Adım 1 ($|A \cap B| = 2$ olanaksızdır):** $F_0$ içinde $A = \{x, y, c\}$ ve $B = \{x, y, d\}$ ($c \ne d$) bulunsaydı, $Z := [n] \setminus \{0, x, y, c, d\}$ kümesindeki her $z \in Z$ için $U_z = \{0, x, y, c, d, z\}$ alt kümesinde $A \cup \{0, d, z\} = B \cup \{0, c, z\}$ yasak yapısını önlemek amacıyla $\{\{c, z\}, \{d, z\}\}$ çiftlerinden en az biri $L_F(0)$'da eksik olmalıydı. Oysa $n \ge 7 \implies |Z| = n - 5 \ge 2$'dir ve farklı $z_1 \ne z_2 \in Z$ için $\{\{c, z_1\}, \{d, z_1\}\} \cap \{\{c, z_2\}, \{d, z_2\}\} = \emptyset$ olduğundan tek bir eksik $\{a, b\}$ çifti her ikisini birden kesemez (bu adım $n = 6$'da $|Z| = 1$ olduğu için çalışmaz ve `n6_class_02` tam bu istisnadan doğar).
- **Adım 2 ($|A \cap B| = 1$ yapısı):** $A = \{u, x_1, x_2\}$ ve $B = \{u, y_1, y_2\}$ ($5$ farklı köşe) $F_0$'da kesişirse, $\{0, u, x_1, x_2, y_1, y_2\}$ üzerinde $A \cup \{0, y_1, y_2\} = B \cup \{0, x_1, x_2\}$ çakışmasını önlemek için $\{x_1, x_2\} = \{a, b\}$ ya da $\{y_1, y_2\} = \{a, b\}$ olmak zorundadır.
- **Adım 3 ($|F_0|$ sayımı):** Adım 1 gereği $\{a, b\}$ çiftini içeren en fazla bir $E_* = \{u, a, b\} \in F_0$ kenarı bulunabilir. $E_* \notin F_0$ ise Adım 1–2 gereği $F_0$ ikişer ikişer ayrıktır ve $|F| \le \binom{n-1}{2} - 1 + \lfloor (n-1)/3 \rfloor = \mathrm{YE}(n) - 1$ olur. $E_* = \{u, a, b\} \in F_0$ ise $F_0 \setminus \{E_*\}$ içindeki kenarlar kendi aralarında ikişer ikişer ayrıktır (hiçbiri $\{a, b\}$ içermez); ayrıca $E \in F_0 \setminus \{E_*\}$ kenarı $E_*$ ile kesişirse kesişim noktası $a$ ya da $b$ olamaz (ör. $E = \{a, p, q\}$ için karşı çiftler $\{u, b\}$ ve $\{p, q\}$ olup hiçbiri $\{a, b\}$ değildir), dolayısıyla $u$ olmak zorundadır. $F_0 \setminus \{E_*\}$ ayrık olduğundan $u$'yu içeren en fazla bir ikinci kenar $E_1 = \{u, c, d\}$ bulunabilir.
  - $E_1$ yoksa $|F_0| \le 1 + \lfloor (n - 4)/3 \rfloor = \lfloor (n - 1)/3 \rfloor$, yani $|F| \le \mathrm{YE}(n) - 1$.
  - $E_1 = \{u, c, d\}$ varsa $\{u, a, b, c, d\}$ tam $5$ köşe kaplar; kalan $n - 6$ köşeye en fazla $\lfloor (n - 6)/3 \rfloor$ ayrık üçlü sığar ve $|F| \le \binom{n-1}{2} - 1 + 2 + \lfloor (n - 6)/3 \rfloor = \binom{n-1}{2} + \lfloor (n - 3)/3 \rfloor$ elde edilir. Eşitlik yalnız $n \equiv 0 \pmod 3$ iken $\mathrm{YE}(n)$'ye ulaşır ve $F_0$'ın tam olarak $\{\{u, a, b\}, \{u, c, d\}\} \cup M$ ($|M| = (n-6)/3$) olmasını, yani $F \cong \mathrm{SF}(n)$ yapısını zorlar. $\blacksquare$

Özetle: $n = 7$ ($n-1=6$, artan köşe $r=0$) ve $n = 8$ ($n-1=7$, artan köşe $r=1$) değerlerinde 5 köşelik 2-yapraklı ayçiçeği kurmak eşleme kenarı sayısını artırmaya yetmediğinden yıldızdan 1 kenar silmek toplam kenar sayısını kesin düşürür (`16 < 17` ve `22 < 23`) `(a)`. $n = 9$'da ise $r = 2$ boşta köşe bulunduğundan $3 + 2 = 5$ köşe üzerine kurulan 2-yapraklı ayçiçeği $+1$ yıldız-dışı kenar kazandırarak $-1$ yıldız kaybını tam dengeler ve ikinci ekstremal sınıf $\mathrm{SF}(9)$'u doğurur `(a)`.

---

## 3. Kesin İfadeli Varsayımlar

Aşağıdaki üç varsayımın hiçbiri kanıtlanmış sonuç değildir; tamamı `(c)` etiketlidir.

### Varsayım 1 — Yıldız Komşuluğunda Kesin Düşüş Varsayımı `(c)`

- **Tam ifade:** $\Delta(F) := \max_{v \in [n]} \deg_F(v)$ olmak üzere,
  $$\forall n \ge 7,\ \forall F \subseteq \binom{[n]}{3}:\quad \left(F \text{ kaçınan ve } 2 \le \binom{n-1}{2} - \Delta(F) \le n - 3\right) \implies |F| \le \mathrm{YE}(n) - 1.$$
- **Dayandığı veri:**
  1. $\binom{n-1}{2} - \Delta(F) \in \{0, 1\}$ sınır durumları Lemma 6 ve Önerme 2.1 ile tam çözülmüştür `(a)`.
  2. $\binom{n-1}{2} - \Delta(F) = p - 1 \ge 2$ ($p \ge 3$) için $\mathrm{SF}(n)$'nin doğal genellemesi olan **$p$-yapraklı ayçiçeği ailesi** ($0$ yıldızından $p-1$ ayrık çift silip $u$ merkezli $p$ yaprak + kalan $n - 2p - 2$ köşede eşleme almak) her $n \ge 2p + 2$ için kaçınandır ve tam olarak $\binom{n-1}{2} + \lfloor (n - 2p + 1)/3 \rfloor \le \mathrm{YE}(n) - 1$ kenar üretir `(a)`; $p = 3$ ve $n \equiv 0, 2 \pmod 3$ iken $\mathrm{YE}(n) - 1$ üst sınırına tam ulaşır (dolayısıyla sağ taraftaki $\mathrm{YE}(n) - 1$ sabiti keskindir).
  3. Küçük $n$ tam taramaları ($n = 7$: $\Delta \in [11, 13]$ için $\max |F| = 15 \le 16$; $n = 8$: $\Delta \in [16, 19]$ için $\max |F| = 22 = \mathrm{YE}(8) - 1$) ve `witnesses/` içindeki 32 ailenin tamamı varsayımla uyumludur `(d)`. ($n = 6$'da $\Delta \in \{7, 8\}$ için $|F| = 11 = \mathrm{YE}(6)$ bulunduğundan $n \ge 7$ koşulu da keskindir `(d)`.)
- **Çürütecek en küçük hesap:** $n = 9$, $m = 30 = \mathrm{YE}(9)$ için $22 \le \Delta(F) \le 26$ (en dar haliyle $\Delta(F) = 26$, yani 2 eksik yıldız kenarı) kısıtı altında kaçınan aile varlık sorgusu (`ILP` veya `SAT`). Böyle 30 kenarlı bir aile bulunursa Varsayım 1 doğrudan çürür.
- **Kanıt için olası yol:** Maksimum dereceli köşe $0$, eksik yıldız kenarları çizgesi $H := K_{n-1} \setminus L_F(0)$ ($s := |E(H)| \in [2, n-3]$) ve yıldız-dışı aile $F_0$ olsun. İlk yapısal basamak bu raporda elementer olarak kanıtlanmıştır (**Yardımcı Lemma 3.1** `(a)`): $F_0$ içinde iki ortak köşeli $A = \{x,y,c\}, B = \{x,y,d\}$ çifti varsa $[n]\setminus\{0,x,y,c,d\}$ içindeki $n-5$ köşenin her biri $E(H)$'de ikişer ikişer ayrık aday çiftlerden en az birini zorlar; dolayısıyla **$s \le n - 6$ iken $F_0$ kesinlikle doğrusaldır** ($|A \cap B| \le 1$, $D(F_0) = \emptyset$) `(a)`. İkinci basamakta doğrusal $F_0$ hiperçizgesinde kesişen her kenar çiftinin $E(H)$'de zorladığı karşıt çiftler üzerinden $|F_0| - \nu(F_0)$ fazlalığının ($\nu$: eşleme sayısı) $s - 1$'i aşamayacağı gösterilerek $|F| \le \mathrm{YE}(n) - 1$ elde edilir.

### Varsayım 2 — Yıldız+Eşleme Rejiminde Ekstremal Sınıfların Mod-3 İkililiği `(c)`

*(Not: Görev metninde örnek biçim olarak anılan yalın "$7 \le n \le N_0$ için her ekstremal aile yıldız+eşlemeye izomorftur" ifadesi, $N_0 \ge 9$ için `ledger/` ile kesinleşen $g_3(9) = 30$ değeri ve `witnesses/t3_n9_agent_30.json` ($\Delta = 27$) tanığıyla **çürütülmüştür** `(d)` + `(a)`. Veri, tekliğin yalnızca $n \not\equiv 0 \pmod 3$ iken korunduğunu göstermektedir.)*

- **Tam ifade:** $I(n)$, $[n]$ üzerinde tam $g_3(n)$ kenarlı kaçınan ailelerin izomorfizm sınıfları kümesi olsun. O zaman:
  $$\forall n \in \mathbb{Z}:\quad \big(n \ge 7 \text{ ve } g_3(n) = \mathrm{YE}(n)\big) \implies |I(n)| = \begin{cases} 1 & (\text{yalnızca } \mathrm{YE}(n)), \text{ eğer } n \equiv 1, 2 \pmod{3}, \\ 2 & (\mathrm{YE}(n) \text{ ve } \mathrm{SF}(n)), \text{ eğer } n \equiv 0 \pmod{3}. \end{cases}$$
- **Dayandığı veri:**
  1. $n = 7 \equiv 1 \pmod 3$ ve $n = 8 \equiv 2 \pmod 3$ için `structure/extremal_n7.json` ve `structure/extremal_n8.json` DRAT sertifikaları $|I(7)| = |I(8)| = 1$ verir `(d)`.
  2. $n = 9 \equiv 0 \pmod 3$ için $g_3(9) = 30 = \mathrm{YE}(9)$ **KESİN**dir (`ledger/`), `YE(9)` ve `SF(9)` tanıkları $|I(9)| \ge 2$ verir `(d)` ve Önerme 2.1 `(a)` gereği $\Delta(F) \ge 27$ bölgesinde bu ikisi dışında hiçbir ekstremal sınıf yoktur.
  3. $n = 12, 15, 18$ ($n \equiv 0 \pmod 3$) için `witnesses/t3_n{12,15,18}_agent_*.json` dosyaları tam $\mathrm{YE}(n)$ kenarlı $\mathrm{SF}(n)$ tanıklarını doğrular `(d)`.
- **Çürütecek en küçük hesap:** $n = 9, m = 30$ için DRAT sertifikalı sınıflandırma (`./sat 9 --siniflandir`) ya da eşdeğer olarak $n = 9, m = 30, \Delta(F) \le 26$ olurluluk hesabı (`\Delta \in \{27, 28\}` sınıfları Lemma 6 ve Önerme 2.1 ile tam belirlendiğinden `(a)`, $|I(9)| > 2 \iff \Delta(F) \le 26$ olan 30 kenarlı kaçınan bir aile vardır). $n \equiv 1 \pmod 3$ dalı için ise (eğer $g_3(10) = 39$ doğrulanırsa) $n = 10, m = 39, \Delta(F) \le 34$ sorgusu en küçük çürütme testidir.
- **Kanıt için olası yol:** İki bölgeli kararlılık (stability) ayrıştırması: $\Delta(F) \ge \binom{n-1}{2} - (n - 3)$ bölgesinde Lemma 6 + Önerme 2.1 + Varsayım 1 doğrudan istenen 1 veya 2 sınıfı verir; $\Delta(F) \le \binom{n-1}{2} - (n - 2)$ bölgesinde ise köşe bağlantılarındaki maksimum eşleme ve $G_{n-1}$ tümevarım sınırlarıyla $|F| \le \mathrm{YE}(n) - 1$ gösterilir.

### Varsayım 3 — Yıldız+Eşlemeyi Aşan Ailelerde Doğrusal Maksimum Derece Sınırı `(c)`

- **Tam ifade:**
  $$\forall n \ge 6,\ \forall F \subseteq \binom{[n]}{3}:\quad \big(F \text{ kaçınan ve } |F| > \mathrm{YE}(n)\big) \implies \Delta(F) \le \left\lfloor \frac{3(n - 1)}{2} \right\rfloor$$
  (karşıt-ters biçimiyle: $\forall n \ge 6$, kaçınan bir $F$ ailesinde $\Delta(F) \ge \lfloor 3(n-1)/2 \rfloor + 1$ ise $|F| \le \mathrm{YE}(n)$).
- **Dayandığı veri:**
  1. $n = 6, 7, 8, 9$ için $g_3(n) = \mathrm{YE}(n)$ kesin olduğundan karşıt-ters ifade tüm kaçınan aileler için geçerlidir `(a)` + `(d)`.
  2. `witnesses/` içinde $\mathrm{YE}(n)$'yi aşan dört ailenin tamamı sınırı sağlar ve tam Steiner sistemlerinde ($n = 21, 25$) üst sınır **tam sayıya kadar keskindir** `(d)`: $n = 20$ için $\Delta = 27 \le 28$; $n = 21$ için $\Delta = 30 \le 30$; $n = 24$ için $\Delta = 33 \le 34$; $n = 25$ için $\Delta = 36 \le 36$. ($n = 5$ sınır dışında bile $K_5^{(3)}$ için $\Delta = 6 = \lfloor 3\cdot 4/2 \rfloor$ eşitliği görülür `(a)`.)
  3. Herhangi bir $(2, 5)$-paketlemesinde (ikişer ikişer en fazla 1 noktada kesişen 5'li bloklar) her köşe en fazla $\lfloor (n-1)/4 \rfloor$ bloğa girer ve blok başına $\binom{4}{2} = 6$ kenar aldığından $\deg(v) \le \frac{3}{2}(n-1)$ sınırı tasarım rejiminde doğaldır `(a)`. Ayrıca $\mathrm{PG}(2,4)$'ten 1 doğru ($10$ kenar) silinip $200 > 196 = \mathrm{YE}(21)$ kenar bırakıldığında bile $0$ köşesine eklenebilecek uyumlu doğru-dışı kenar sayısı $0$'dır `(d)`.
- **Çürütecek en küçük hesap:** İki bağımsız uçtan sınanabilir: (i) $n = 10, m = 40$ için $\Delta(F) \ge 14$ kısıtlı varlık araması ($g_3(10) = 39$ çıkarsa bu aralık zaten boş çıkar; dolayısıyla $n = 10$'da kanıt yükünü yalnızca $10 \le \deg(v) \le 13$ penceresine indirger); (ii) $|F| > \mathrm{YE}(n)$ olduğu zaten bilinen en küçük tam düzlem boyutu $n = 21$'de $m = 197 = \mathrm{YE}(21) + 1$ ve $\deg_F(0) \ge 31$ kısıtlı olurluluk sorgusu.
- **Kanıt için olası yol:** Aşağıdaki elementer bağlantı-komşuluğu ayrılma özdeşliği ile $V(F)$ açığının birleştirilmesi:
  - **Yardımcı Lemma 3.2 (Bağlantı-Komşuluğu Ayrılması) `(a)`:** Her kaçınan $F$ ailesi, her $0 \in [n]$ köşesi ve $F_0 = \{e \in F : 0 \notin e\}$ olmak üzere her $\{u, w\} \in D(F_0)$ çifti için
    $$\deg_{L_F(0)}(u) + \deg_{L_F(0)}(w) \le n + 1.$$
    *İspat:* $\{u, p, q\}, \{w, p, q\} \in F_0$ olsun. $[n] \setminus \{0, u, w, p, q\}$ içindeki $n - 5$ köşenin her biri ($v$), $\{0, u, v\} \cup \{w, p, q\} = \{0, w, v\} \cup \{u, p, q\}$ çakışmasını önlemek için $L_F(0)$'da $u$ ve $w$'den en fazla birine komşu olabilir ($\le n - 5$ katkı); $\{p, q\}$ köşeleri en fazla $2 + 2 = 4$ ve $\{u, w\}$ kenarının kendisi en fazla $2$ katkı verir; toplam $\le (n - 5) + 4 + 2 = n + 1$. $\blacksquare$
  - $\deg_F(0)$ büyüdükçe $L_F(0)$'daki ortalama derece artar, bu da Yardımcı Lemma 3.2 üzerinden $|D(F_0)|$ kümesini daraltarak $V(F) = 2|E(F)| - |\partial F| - |D(F)|$ değerini aşağı çeker; oysa $|F| \ge \mathrm{YE}(n) + 1$ için $V(F) \ge 2 - 2\lceil 2(n-1)/3 \rceil$ gereklidir `(a)`.

---

## 4. Varsayımların Eldeki Veriye Karşı Sınanması

`structure/test_conjectures.py` betiğiyle (`AGENTS.md` §2 ve §4 kurallarına uygun olarak en fazla 4 iş parçacığıyla, **yalnızca $n \le 8$** üzerinde tam çözücü sorguları ve **$n \ge 9$ için yalnızca mevcut `witnesses/` dosyaları** üzerinde değerlendirme yapılarak) üç varsayım da sınanmıştır `(d)`:

### 4.1. Küçük $n$ ($n = 6, 7, 8$) Tam Derece-Tavanı Sınaması (Varsayım 1, 2, 3)

$\Delta(F) \le D_{\text{üst}}$ kısıtı altında maksimum kaçınan aile kenar sayısı $M(n, D_{\text{üst}})$ hesaplanmıştır (`structure/conjecture_tests.json`) `(d)`:

- **$n = 6$ ($\mathrm{YE}(6) = 11$, $\binom{5}{2} = 10$):**
  $$M(6, 10..6) = 11,\quad M(6, 5) = 10,\quad M(6, 4) = 8,\quad M(6, 3) = 6,\quad M(6, 2) = 4,\quad M(6, 1) = 2.$$
  Burada $D_{\text{üst}} \in \{6, 7, 8, 9\}$ için hâlâ $|F| = 11 = \mathrm{YE}(6)$ elde edilir; bu sonuç Varsayım 1 ve Varsayım 2'de neden $n \ge 7$ alt sınırının zorunlu olduğunu doğrular `(d)`. Varsayım 3'ün karşıt-ters eşiği $\lfloor 3\cdot 5/2 \rfloor + 1 = 8$ olup $\Delta \ge 8$ için $|F| \le 11 = \mathrm{YE}(6)$ sağlanır `(d)`.

- **$n = 7$ ($\mathrm{YE}(7) = 17$, $\binom{6}{2} = 15$):**
  | $D_{\text{üst}}$ | $15$ | $14$ | $13 \dots 10$ | $9 \dots 6$ | $5$ | $4$ | $3$ | $2$ | $1$ |
  |---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
  | $M(7, D_{\text{üst}})$ | **17** | **16** | **15** | **14** | 11 | 9 | 7 | 4 | 2 |

  Varsayım 1'in $n = 7$ yakası $11 \le \Delta(F) \le 13$ aralığıdır; bu aralıkta $\max |F| = 15 = \mathrm{YE}(7) - 2 \le 16$ olup Varsayım 1 tam olarak doğrulanmıştır `(d)`.

- **$n = 8$ ($\mathrm{YE}(8) = 23$, $\binom{7}{2} = 21$):**
  Yıldız komşuluğu olurluluk sorguları `(d)` (ayrıca $m = 23, D_{\text{üst}} = 20$ olursuzluğu `extremal_n8.json` DRAT sertifikasıyla da sabittir):
  - $m = 23$: $D_{\text{üst}} = 21$ olurlu (`[21,7^6,6]`); $D_{\text{üst}} = 20$ **olursuz** $\implies M(8, 20) \le 22$.
  - $m = 22$: $D_{\text{üst}} = 20$ olurlu (`[20,8,7,7,6^4]`); **$D_{\text{üst}} = 19$ olurlu (`[19,9,7,7,6^4]`)**; **$D_{\text{üst}} = 18$ olursuz** $\implies M(8, 19) = 22 = \mathrm{YE}(8) - 1$ ve $M(8, 18) = 21 = \mathrm{YE}(8) - 2$.
  Burada $D_{\text{üst}} = 19$ ($\binom{7}{2} - 2$) noktasında bulunan `[19,9,7,7,6,6,6,6]` ailesi tam olarak Bölüm 3'te tanımlanan **3-yapraklı ayçiçeği** ailesidir ($p = 3$, $n = 8$) ve Varsayım 1'in sağ tarafındaki $\mathrm{YE}(n) - 1$ sınırının **daraltılamaz (keskin)** olduğunu somut olarak gösterir `(a)` + `(d)`.

### 4.2. Büyük $n$ (`witnesses/`) ve Ek $V(F) = 0$ Yapısal Sınaması

1. **`witnesses/` sınaması:** `witnesses/` altındaki 32 dosyanın tamamı ve $p \in \{2, 3\}$, $n \in [2p+2, 15]$ için üretilen 18 adet $p$-yapraklı ayçiçeği ailesi Varsayım 1, Varsayım 2 ve Varsayım 3'e karşı sınanmış; **sıfır ihlal** bulunmuştur (`structure/conjecture_tests.json`) `(d)`.
2. **$V(F) = 2|E| - |\partial F| - |D(F)| = 0$ eşitlik sınamasından çıkan önemli negatif bulgu:** `ledger/LOGBOOK.md` içinde $Z(n) = 0$ ($n = 5, 6, 7, 8$) her iki ILP hattıyla doğrulanmıştır `(d)`. İlk bakışta boş olmayan ailelerde $V(F) = 0$ eşitliğinin yalnızca $(2, 5)$-paketlemelerinde ($K_5^{(3)}$, $\mathrm{PG}(2,4)$, $\mathrm{AG}(2,5)$) sağlandığı sanılabilir. Ancak $n = 4..7$ üzerinde yürüttüğümüz katmanlı $V$-maksimizasyonu (`test_conjectures.py` §2) bu saf tahmini **çürüten** ikinci bir kesişen aile sınıfı ortaya çıkarmıştır `(d)` + `(a)`:
   - $[n] = A \sqcup B$, $|A| = 3$, $|B| = b = n - 3$ ayrışımında $A$'dan 2, $B$'den 1 köşe alan tüm üçlülerden oluşan $H_{2,1}(3, b)$ ailesi ikişer ikişer kesişir (dolayısıyla ayrık çift içermez ve her $n$ için kaçınandır) `(a)`.
   - Bu aile için $|E| = 3b$, $|\partial| = 3 + 3b$, $|D| = 3 + \binom{b}{2}$ ve
     $$V\big(H_{2,1}(3, b)\big) = 6b - (3 + 3b) - \left(3 + \frac{b(b-1)}{2}\right) = -\frac{(b - 3)(b - 4)}{2}$$
     olup **$b = 3$ ($n = 6, |E| = 9, \text{deg}=[6^3, 3^3]$) ve $b = 4$ ($n = 7, |E| = 12, \text{deg}=[8^3, 3^4]$) için $V(F) = 0$ eşitliğini sağlar** `(a)` + `(d)`! $b \ge 5$ ($n \ge 8$) olduğunda ise kuadratik $\binom{b}{2}$ terimi baskın gelerek $V < 0$ yapar. Bu bulgu nedeniyle Varsayım 3, saf "$V(F)=0 \iff (2,5)$-paketlemesi" iddiası üzerine kurulmamıştır.

---

## 5. $n^*$ (Yıldız+Eşlemenin İlk Aşıldığı $n$) Hakkında Verinin Dediği ve Demediği

Tanım (`PROBLEM.md` §3c): $n^* := \min \{ n \ge 6 : g_3(n) > \mathrm{YE}(n) \}$.

### 5.1. Verinin $n^*$ Hakkında DEDİĞİ

1. **$10 \le n^* \le 20$ aralığı kesindir:** Alt sınır $n^* \ge 10$, $n = 6$ elementer kanıtı `(a)` ve $n = 7, 8, 9$ için `ledger/` altındaki imzalı kayıtlarla ($g_3(7)=17$, $g_3(8)=23$, $g_3(9)=30$) sabittir `(d)`. Üst sınır $n^* \le 20$, `witnesses/t3_n20_construction_180.json` ($180 > 177 = \mathrm{YE}(20)$) tanığının `tools/verify.py` doğrulamasıyla sabittir `(a)`.
2. **Yıldızın yerel tedirgemeleri $n^*$'ı üretemez:** Tam yıldız (Lemma 6) ve 1-eksik yıldız (Önerme 2.1) hiçbir $n \ge 7$ değerinde $\mathrm{YE}(n)$'yi aşamaz `(a)`; $p \ge 3$ yapraklı ayçiçekleri ise $\mathrm{YE}(n) - 1$'in de altında kalır `(a)`. Dolayısıyla $g_3(n) > \mathrm{YE}(n)$ sıçraması yıldız etrafındaki yerel değişimlerden değil, tamamen farklı bir küresel rejimden (düşük maksimum dereceli blok/tasarım yapıları) gelmek zorundadır.
3. **$\mathrm{PG}(2,4)$ ve $\mathrm{AG}(2,5)$ nokta silmelerinin neden tam $n = 20$'de eşiği geçtiği:** Özellik 1.3 gereği $\mathrm{PG}(2,4)$'ten $s$ nokta silindiğinde kalan 4'lü doğruların her biri $V(K_4^{(3)}) = -4$ açık üretir `(a)`. $s = 1$ ($n = 20$, beş adet 4'lü doğru) için $V = -20$ açığı $|E| = \binom{20}{2} + V/2 = 190 - 10 = 180 > 177 = \mathrm{YE}(20)$ verirken, $s = 2$ ($n = 19$, sekiz adet 4'lü ve bir adet 3'lü doğru) için $|E| = 153 < 159 = \mathrm{YE}(19)$ değerine düşer `(a)`.

### 5.2. Verinin $n^*$ Hakkında DEMEDİĞİ

1. **Veri $n^* = 20$ olduğunu KANITLAMAZ:** $n \in \{10, 11, \dots, 19\}$ aralığında $\mathrm{YE}(n)$'yi aşan tanık bulunmaması veya `ledger/LOGBOOK.md` içindeki `n=10 m>=40` çalışmasının henüz tamamlanmamış olması bir üst sınır kanıtı değildir (`AGENTS.md` §5). Özellikle Lemma 3, $g_3(9) = 30$'dan yalnızca $g_3(10) \le \lfloor 10 \cdot 30 / 7 \rfloor = 42$ üst sınırını verir `(a)`; $40, 41, 42$ değerlerini elemek için doğrudan $n = 10$ kanıt hesabı gerekir.
2. **Veri $n = 9, 12, 15, 18$'deki yıldız-dışı $\mathrm{SF}(n)$ ailelerinin $n^*$'a yaklaşma belirtisi olduğunu SÖYLEMEZ:** Bu aileler tasarım rejimine geçişin öncüsü değil, $n \equiv 0 \pmod 3$ iken eşlemeden artan $r = 2$ köşenin 2-yapraklı ayçiçeğine dönüştürülmesinden doğan periyodik sınır ikizleridir `(a)` ve kenar sayıları tam $\mathrm{YE}(n)$'ye eşittir.
3. **Veri "$n \ge n^*$ olan her $n$ için $g_3(n) > \mathrm{YE}(n)$" (monotonluk) iddiasını SÖYLEMEZ:** $n = 20, 21$ ve $n = 24, 25$ için $g_3(n) > \mathrm{YE}(n)$ kanıtlı olduğu halde **`n = 22` ve `n = 23` için $g_3(n) > \mathrm{YE}(n)$ olup olmadığı eldeki veride AÇIKTIR**: `witnesses/` içindeki en büyük aileler $n = 22, 23$'te hâlâ $\mathrm{YE}(22) = 217$ ve $\mathrm{YE}(23) = 238$'dir ($\mathrm{AG}(2,5)$'ten 3 ve 2 nokta silmek $200 < 217$ ve $231 < 238$ verir `(a)`; $\mathrm{PG}(2,4)$'e 22'nci bir $x$ köşesi eklemek ise $L_F(x)$'teki her iki kenarın kesişmek ve aynı 5-doğruya düşmemek zorunda kalması nedeniyle en fazla $5$ ek kenar getirip $210 + 5 = 215 < 217$ düzeyinde kalır `(a)`).
4. **`[Z26]` veya `[HMY26]` ön baskıları (doğru olsalar bile) $n^*$'ı BELİRLEMEZ:** Hakemsiz ön baskı `[Z26]` (doğrulanmadı `(c)`, kanıt zincirinde kullanılmaz) $g_3(n) \le \binom{n}{2}$ üst sınırını öne sürer; ancak $n \in [10, 19]$ için $\mathrm{YE}(n) = \binom{n}{2} - \lceil 2(n-1)/3 \rceil < \binom{n}{2}$ olduğundan bu üst sınır tek başına $g_3(n)$'nin $\mathrm{YE}(n)$ ile $\binom{n}{2}$ arasına düşüp düşmediğini çözmez `(a)`. Benzer biçimde `[HMY26]` (doğrulanmadı `(c)`) yalnızca $r \ge 4$ için yeterince büyük $n$'de yıldız+eşlemenin ($\Theta(n^{r-1})$) $O(n^2)$ boyutlu blok tasarımlarına baskın geldiğini ele alır; $r = 3$'te her iki yapı da $\frac{1}{2}n^2 + O(n)$ mertebesinde yarıştığından $r \ge 4$ davranışı $r = 3$'e taşınamaz `(a)`.

PARTIAL: 3 varsayım (Varsayım 1: yıldız komşuluğu kesin düşüşü; Varsayım 2: mod-3 ekstremal sınıf ikililiği; Varsayım 3: aşan ailelerde doğrusal maksimum derece sınırı) formüle edildi; Önerme 2.1 (max_deg = C(n-1,2)-1 sınırı) elementer olarak ispatlandı ve her üç varsayım n <= 8 tam sorguları ile witnesses/ altındaki 32 tanık üzerinde doğrulandı.
