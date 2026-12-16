# A hattı modül sözleşmesi (`lineA_ilp/api.py`)

A hattı, `g_3(n)` için ajanın yazdığı 0-1 modelidir (çözücü: HiGHS, Python paketi `highspy`).
Kitin araçları bu modülü yalnızca aşağıdaki üç fonksiyon üzerinden çağırır. İmzalar ve dönüş
biçimi birebir böyle olmalıdır; kapı testi (`./py tools/gate.py --line A`) bunları sınar.

Model, `PROBLEM.md` §1'deki tanımı kodlar. "Yalın model" = yalnızca tanım (ek kısıt yok).
"G_k kısıtları" = `PROBLEM.md` §5: verilen her `k` için, `k` elemanlı her köşe kümesinin
içindeki kenar sayısı `≤ known_g[k]`.

Kod dili kuralı (AGENTS.md §0): bütün adlar, açıklamalar, docstring'ler, günlük iletileri ve
`lineA_ilp/README.md`, `lineA_ilp/NOTES.md` dosyaları İngilizce yazılır.

```python
def feasible_fixed(n: int, edges: list, known_g: dict) -> bool:
    """Fix the edge variables to EXACTLY the family `edges` (its triples are 1, every other
    triple is 0). Return True if the model is feasible under the definition constraints and
    the G_k constraints of known_g, False if it is infeasible. known_g may be empty.
    edges: [[a, b, c], ...]  with 0 <= a < b < c < n."""

def solve_max(n: int, threads: int, time_limit_s: float, log_path: str) -> dict:
    """Maximise the number of edges in the PLAIN model (no G_k, no other extra constraint)."""

def solve_exists(n: int, m: int, known_g: dict, threads: int, time_limit_s: float,
                 log_path: str) -> dict:
    """'Is there an avoiding family with at least m edges?'  Definition constraints +
    (number of edges >= m) + the G_k constraints for every k in known_g with 6 <= k <= n-1.
    Example of known_g: {6: 11, 7: 17, 8: 23}. The keys are integers."""
```

## Dönüş sözlüğü (`solve_max` ve `solve_exists`)

| Alan | Tür | Anlam |
|---|---|---|
| `status` | str | `"OPTIMAL"`, `"FEASIBLE"`, `"INFEASIBLE"`, `"TIME_LIMIT"` ya da `"ERROR"` |
| `objective` | int ya da None | bulunan ailenin kenar sayısı |
| `dual_bound` | float ya da None | çözücünün bildirdiği üst sınır (yuvarlamadan) |
| `edges` | liste ya da None | bulunan aile: `[[a, b, c], ...]` |
| `solver` | str | ör. `"HiGHS 1.16.0"` |
| `nodes` | int | dal-sınır düğüm sayısı (bilinmiyorsa 0) |
| `seconds` | float | duvar saati süresi |

Durumların anlamı:
- `solve_max`: en iyi çözüm bulundu ve kanıtlandıysa `OPTIMAL` (`objective`, `dual_bound`, `edges` dolu;
  `dual_bound` ile `objective` arasındaki fark `1e-6`'dan küçük olmalı). Süre dolduysa `TIME_LIMIT`.
- `solve_exists`: aile bulunduysa `FEASIBLE` (`edges` dolu, en az `m` kenar); olmadığı kanıtlandıysa
  `INFEASIBLE`; süre dolduysa `TIME_LIMIT`.
- Çözücünün başka her durumu `ERROR`'dur. Emin olunmayan hiçbir durum `OPTIMAL` ya da `INFEASIBLE`
  diye döndürülmez.

## Zorunlu çözücü ayarları

- `threads` → HiGHS `threads` seçeneği. `time_limit_s` → HiGHS `time_limit` seçeneği.
- `mip_rel_gap = 0` ve `mip_abs_gap = 0` (amaç tam sayı; boşluk tam kapanmalı).
- `log_path` → HiGHS günlüğü bu dosyaya yazılır (`log_file`). `KIT643_VERBOSE` ortam değişkeni
  tanımlıysa günlük ayrıca konsola da yazılır (uzun çalıştırmalarda kullanıcı ilerlemeyi görür);
  tanımlı değilse konsol sessiz kalır.
- Sayısal toleranslar varsayılanında bırakılabilir; değiştirilirse `NOTES.md`'ye yazılır.
- **HiGHS iş parçacığı kuralı (sık yapılan hata).** HiGHS, süreç başına TEK bir küresel iş parçacığı
  zamanlayıcısı tutar; aynı süreçte farklı bir `threads` değeriyle (ya da önce hiç ayarlamadan, sonra
  ayarlayarak) çözüm yapılırsa ikinci çözüm hata verir (model durumu "Not Set" kalır). Bu yüzden:
  (1) her `Highs()` örneğinde `threads` seçeneğini AÇIKÇA ayarla; `feasible_fixed` içinde 2 kullan
  (kapı testi öteki çağrılarda `threads = 2` verir); (2) bir önceki çözümden farklı bir iş parçacığı
  sayısıyla çözmeden hemen önce `highspy.Highs.resetGlobalScheduler(True)` çağır. İkisini `api.py`
  içinde tek bir yardımcı fonksiyonda topla. Kit ayrıca her kanıt çalıştırmasını taze bir süreçte başlatır.

## Modelleme notları

- Kenar değişkenleri: her üçlü için bir 0-1 değişken. Yardımcı değişken kullanılıyorsa (ör. her
  6-kümenin her ayrılışı için), "iki üçlü de seçiliyse yardımcı değişken 1'dir" yönü zorunludur;
  yalnızca ters yön yetmez (o zaman "en fazla bir ayrılış" kısıtı hiçbir şeyi yasaklamaz).
- `solve_exists`'e `PROBLEM.md` §5'teki TAM ve SIRA güçlendirmeleri eklenebilir; ama eklenirse
  `NOTES.md`'de belirtilmeli ve ölçümle yararı gösterilmelidir. §5 dışındaki hiçbir ek kısıt
  eklenemez.
- `feasible_fixed` ve `solve_max` her zaman güçlendirmesizdir (`feasible_fixed`'de yalnızca
  verilen `known_g` kullanılır).
- Fonksiyonlar birbirinden bağımsız çağrılabilir olmalı; modül içe aktarılırken hesap yapılmaz,
  dosya yazılmaz.
- Modül birden fazla dosyadan oluşabilir (`lineA_ilp/model.py` gibi); giriş noktası `api.py`'dir.
