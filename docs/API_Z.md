# Denetim modülü sözleşmesi (`audit_ilp/api.py`)

Denetim modülü, `PROBLEM.md` §8'deki sayıyı hesaplar:

    W(n; a, b) = max { 2|E(H)| − a·|∂H| − b·|D(H)| : H, [n] üzerinde kaçınan aile }

(`a = b = 1` hali `Z(n)`'dir.) Çözücü: HiGHS (`highspy`). Kitin araçları modülü yalnızca aşağıdaki
iki fonksiyon üzerinden çağırır; kapı testi (`./py tools/gate.py --line ZA`) bunları sınar.
Modül `lineA_ilp/` içindeki kodu içe aktarabilir (tanım kısıtlarını yeniden yazmak gerekmez).

Kod dili kuralı (AGENTS.md §0): kod, açıklamalar ve `audit_ilp/README.md` İngilizce yazılır.

```python
def zhang_fixed(n: int, edges: list, w_shadow: int, w_d: int, known_g: dict):
    """Fix the edge variables to EXACTLY the family `edges` and return the optimal value of the
    audit model as an int, or None if the fixed model is infeasible (the family is not
    avoiding, or it violates a G_k row of known_g).
    For an avoiding family the value must equal 2|E| - w_shadow*|shadow| - w_d*|D|."""

def solve_zhang(n: int, w_shadow: int, w_d: int, known_g: dict, threads: int,
                time_limit_s: float, log_path: str) -> dict:
    """Maximise 2|E| - w_shadow*|shadow| - w_d*|D| over all avoiding families on [n].
    known_g: certified values g(k) that may be used as G_k rows for 6 <= k <= n
    (k = n is the cap on the total number of edges). The weights are non-negative integers."""
```

## Model

Tanım kısıtlarına (A hattındaki gibi) ek olarak, her nokta çifti `p = {x, y}` için iki 0-1 değişken:

- `s_p` (gölge): `p`'yi içeren her üçlü `e` için `s_p ≥ x_e`.
- `d_p` (D kümesi): `p`'den ayrık her `{a, b}` çifti için `d_p ≥ x_{x,a,b} + x_{y,a,b} − 1`.

Amaç: `2·Σ x_e − w_shadow·Σ s_p − w_d·Σ d_p` en büyüklenir. Ağırlıklar negatif olmadığından en
iyi çözümde `s_p` ve `d_p` tam olarak gölge ve `D` göstergeleridir. (Ağırlık 0 ise ilgili
değişkenler serbest kalır; bu, amaç değerini değiştirmez.)

## Dönüş sözlüğü (`solve_zhang`)

`docs/API_A.md` ile aynı alanlar: `status`, `objective` (int), `dual_bound`, `edges` (en büyükleyen
aile), `solver`, `nodes`, `seconds`. `OPTIMAL` yalnızca en iyi değer kanıtlandığında döner
(`dual_bound` ile `objective` farkı `1e-6`'dan küçük); süre dolarsa `TIME_LIMIT`; başka her durum `ERROR`.

## Zorunlu ayarlar ve izin verilen ek kısıtlar

- `threads`, `time_limit_s`, `log_path`, `KIT643_VERBOSE`: `docs/API_A.md` ile aynı.
  `mip_rel_gap = 0`, `mip_abs_gap = 0`. `docs/API_A.md`'deki "HiGHS iş parçacığı kuralı" burada da
  geçerlidir (`zhang_fixed` içinde `threads = 2`).
- `solve_zhang` içinde izin verilen ek kısıtlar: `known_g`'deki G_k satırları ve SIRA
  (`PROBLEM.md` §8). Başka hiçbir ek kısıt eklenemez. Özellikle [Z26]'nın iddia ettiği
  eşitsizlik (ya da ondan çıkan herhangi bir sınır) modele KONAMAZ: sınanan şey odur.
- `zhang_fixed` içinde yalnızca `known_g` satırları kullanılır (SIRA yok).
- Fonksiyonlar birbirinden bağımsız çağrılabilir olmalı; modül içe aktarılırken hesap yapılmaz.

## Bilinen değerler (kapı testi bunları sınar)

| n | W(n; 1, 1) | W(n; 1, 0) | W(n; 0, 1) |
|---|---|---|---|
| 5 | 0 | 10 | 10 |
| 6 | 0 | 10 | 14 |
| 7 | 0 | 13 | 17 |
