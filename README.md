# quarticmono-lab

Thí nghiệm exact về phương trình Diophantine `L_j·F_r + 2s·F_j = q²`
(`L`, `F` là số Lucas và Fibonacci), gợi ý từ abstract của bài
"Monogenic cyclic quartic fields containing Q(√5)" (Junyu Lu,
arXiv:2612.38379, nộp 23/12/2026). Abstract khẳng định: danh sách 7
trường quartic cyclic monogenic totally real chứa `Q(√5)` của Gras là
đầy đủ; có đúng **17 bộ ba** `(j, r, s)` với `j, r` dương, `r` lẻ,
`s = ±1` sao cho `L_j·F_r + 2s·F_j` là số chính phương; điều kiện
conductor chọn 11 trong số đó, mỗi bộ cho một lớp generator.

Lab này chỉ đọc abstract, không tái lập chứng minh (Hilbert
reciprocity, tính tuần hoàn Jacobi) hay điều kiện conductor của tác
giả. Thay vào đó lab census exact điều kiện Diophantine bằng số
nguyên lớn (`math.isqrt`), giải thích hai họ `r = 1` và `r = 3` bằng
đồng nhất thức rút về số Fibonacci chính phương, và thăm dò các nới
lỏng (`r` chẵn, hệ số khác `±2`) cùng sàng modulo đứng sau lập luận
tuần hoàn Jacobi. Chỉ dùng thư viện chuẩn Python; float chỉ xuất
hiện ở bảng heuristic kỳ vọng.

## Phát hiện chính (số liệu từ `benchmarks/bench.py`, 10 bảng, ~23 giây)

- **Census exact khớp con số 17 của abstract, và ổn định rất sớm.**
  Quét `1 ≤ j, r ≤ bound`, `r` lẻ, cả hai dấu: đúng 17 bộ ba ở mọi
  bound từ 20 tới 2000 (bound 2000 mất ~20 giây vì số nguyên hàng
  nghìn chữ số). Bộ ba lớn nhất chỉ là `j = 15`, `r = 11` — toàn bộ
  hiện tượng nằm ở chỉ số nhỏ, phần còn lại của lưới tới 2000 trống
  hoàn toàn. Đây là kiểm chứng tính toán độc lập cho danh sách 17,
  không phải chứng minh tính đầy đủ.
- **12/17 bộ ba được giải thích trọn vẹn bởi Fibonacci chính
  phương.** Đồng nhất thức exact (kiểm trong test): `r=1, s=-1` cho
  `L_j - 2F_j = F_{j-3}`; `r=1, s=+1` cho `L_j + 2F_j = F_{j+3}`;
  `r=3, s=+1` cho `2L_j + 2F_j = 4F_{j+1}`; `r=3, s=-1` cho
  `2L_j - 2F_j = 4F_{j-1}`. Vì chỉ số Fibonacci chính phương tới
  2000 là đúng `{0, 1, 2, 12}` (census exact; định lý cổ điển nói
  đây là tất cả), bốn công thức dự đoán đúng 12 bộ ba `r ∈ {1, 3}`,
  khớp census từng bộ một — kể cả hai bộ cho `q = 0` và cặp
  `j = 9/15, q = 12` sinh từ `F_12 = 144`.
- **Chỉ 5 bộ ba "thật sự mới" với `r ≥ 5`:** `(j,r,s,q)` =
  `(3,5,-1,4)`, `(1,9,+1,6)`, `(2,9,-1,10)`, `(12,9,+1,106)`,
  `(8,11,+1,65)`. Phân bố theo `r`: `{1: 6, 3: 6, 5: 1, 9: 3, 11: 1}`
  — `r = 7` trống, `r = 9` bất ngờ đông thứ hai sau hai họ cổ điển.
- **Ba cách chia 17 thành 11/6 khác nhau — cẩn thận với con số 11.**
  `s = -1` có 11 bộ, `r > 1` có 11 bộ, `j` lẻ có 11 bộ. Abstract nói
  điều kiện conductor chọn 11 bộ nhưng không nói 11 bộ nào; lab
  **không** đồng nhất bất kỳ cách chia nào ở trên với lựa chọn
  conductor. Đây là ví dụ sạch về việc khớp số lượng không phải khớp
  tập hợp.
- **Nới lỏng `r` chẵn cho 11 bộ ba nữa (bound 200), phần lớn là
  bóng của họ cũ.** `F_2 = F_1` nên `r = 2` lặp lại đúng 6 bộ của
  `r = 1`; còn lại `(1,4,-1,1)`, `(3,4,+1,4)`, `(3,6,+1,6)`,
  `(9,6,+1,26)` và bộ đẹp nhất `(12,12,+1,216)`, nơi
  `F_12·(L_12+2) = 144·324 = 12²·18²`. Điều kiện `r` lẻ của abstract
  loại đúng các bóng này.
- **Hệ số `c = ±2` không phải cực trị duy nhất.** Census
  `L_j·F_r + c·F_j` (`r` lẻ, bound 200) cho số bộ ba theo
  `c = -6..6`: `4, 2, 5, 3, 11, 5, 3, 5, 6, 7, 4, 1, 8`. `c = -2`
  đông nhất (11) nhờ hai họ `r = 1, 3` cùng đóng góp phía âm, nhưng
  `c = +6` (8) và `c = +3` (7) vượt `c = +2` (6); `c = +5` chỉ có
  đúng 1 bộ. Tính đặc biệt của `±2` nằm ở ý nghĩa số học (trường
  quartic), không nằm ở mật độ nghiệm.
- **Sàng modulo giết khoảng một nửa lớp dư mỗi modulus.** Tỉ lệ lớp
  `(j, r lẻ, s)` modulo chu kỳ Pisano sống sót qua điều kiện thặng
  dư bậc hai: `m=16` chỉ 0,444 (mạnh nhất trong bảng), `m=11` 0,530,
  `m=31/61/101` quanh 0,51–0,52, `m=4` yếu nhất 0,778. Tích ngây thơ
  11 modulus là `1,9e-3` (không khẳng định độc lập) — minh họa định
  lượng cho cơ chế tuần hoàn Jacobi mà abstract dùng, dù chứng minh
  thật cần chọn modulus phụ thuộc chỉ số.
- **Mô hình ngẫu nhiên dự đoán ít hơn thực tế.** Kỳ vọng heuristic
  `Σ 1/(2√v)`, `v ≈ φ^{j+r}/√5`, hội tụ về ~11,3 bộ ba, trong khi
  thực tế có 17 — phần dư tập trung hết ở chỉ số nhỏ (bound 4 đã có
  7 bộ so kỳ vọng 4,3), đúng nơi các đồng nhất thức cấu trúc tạo
  nghiệm thay vì ngẫu nhiên. Ngoài bound 16 không còn bộ nào, trong
  khi đuôi heuristic từ 16 tới vô cùng vẫn còn ~0,5 kỳ vọng.
- **Lucas chính phương cũng hiếm như Fibonacci:** chỉ số `i ≤ 2000`
  với `L_i` chính phương là đúng `{1, 3}`.

## Chạy

```bash
python3 -m unittest discover -s tests -v   # 15 test, ~1 giây
python3 -m benchmarks.bench                # 10 bảng, ~23 giây
```

## Cấu trúc

- `quarticmonolab/core.py` — bảng Fibonacci/Lucas exact, census,
  dự đoán họ `r = 1, 3` từ Fibonacci chính phương, chu kỳ Pisano,
  sàng modulo, heuristic kỳ vọng.
- `tests/test_quarticmono.py` — đồng nhất thức, danh sách 17,
  nới lỏng `r` chẵn/hệ số, sàng và heuristic.
- `benchmarks/bench.py` — 10 bảng số liệu ở trên.

## English summary

Exact census of `L_j·F_r + 2s·F_j = q²` (Lucas/Fibonacci), motivated
by the abstract of arXiv:2612.38379, which states there are exactly
seventeen triples `(j, r, s)`, `r` odd, `s = ±1`. The census finds
exactly those 17 already at bound 20 and none more up to bound 2000
(largest indices `j = 15`, `r = 11`). Twelve of the 17 (all `r = 1`
and `r = 3`) reduce via exact identities to square Fibonacci numbers
(indices `{0, 1, 2, 12}`); only five have `r ≥ 5`. Three different
partitions split the 17 as 11/6, so the abstract's "conductor selects
eleven" cannot be identified from counts alone. Relaxations: even
`r` gives 11 more (mostly shadows of `r = 1`), and coefficient
variants `c = -6..6` give `4,2,5,3,11,5,3,5,6,7,4,1,8` hits.
Modular sieve survival per modulus is ~0.44–0.78; a random-model
heuristic predicts ~11.3 hits versus the actual 17, the excess being
structural at tiny indices. Standard library only; 15 tests.

## Nguồn

- Junyu Lu, "Monogenic cyclic quartic fields containing Q(√5)",
  arXiv:2612.38379, nộp 23/12/2026, https://arxiv.org/abs/2612.38379
  (chỉ đọc abstract; khẳng định 7 trường/17 bộ ba/11 conductor là
  của tác giả, lab kiểm chứng phần census và không tái lập chứng
  minh hay điều kiện conductor).
