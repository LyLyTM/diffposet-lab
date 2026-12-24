# diffposet-lab

Thí nghiệm exact về tăng trưởng hạng của poset vi phân (differential posets),
gợi ý từ abstract của bài "Rank growth in differential posets"
(Shaheen Nazir, Syed Waqar Ali Shah, arXiv:2612.38670, nộp 23/12/2026).
Abstract khẳng định: nếu `P` là poset `r`-differential với cỡ hạng `p_n`
và `Delta` là sai phân lùi `Delta p_n = p_n - p_{n-1}` thì

```
Delta^k p_n >= r^d / (2^d d!) * C(n-d-1, d-1)
    với 0 <= k <= r, d >= 1, n >= 2d.
```

Lab này chỉ đọc abstract, không tái lập chứng minh của tác giả. Thay vào đó
lab dựng các ví dụ cổ điển một cách exact — dàn Young `Y`, dàn Fibonacci
`Z(r)` bằng phép dựng phản chiếu của Stanley, và các tích — kiểm chứng đồng
nhất thức toán tử `D U - U D = r I` trên các cắt cụt hữu hạn, đo độ chùng
của cận trên các ví dụ đó, thử xem điều gì vỡ khi nới lỏng giả thiết
(`k > r`, chỉ giữ điều kiện đường chéo, chỉ giữ điều kiện ngoài đường chéo),
và liệt kê mọi mở rộng một hạng của các cắt cụt nhỏ. Toàn bộ số học nguyên /
`Fraction` exact, chỉ dùng thư viện chuẩn Python.

## Phát hiện chính (số liệu từ `benchmarks/bench.py`)

- **Cận đúng nhưng rất chùng trên mọi ví dụ cổ điển đã kiểm.** Tám họ
  (`Y`, `Z(1)`, `Z(2)`, `Z(3)`, `YxY`, `YxZ(1)`, `Z(1)xZ(1)`, `YxYxY`),
  mọi `k <= r`, `d in {1,2,3,5,8}`, `n <= 200`: 0 vi phạm. Tỉ số chùng
  tối thiểu `Delta^k p_n / cận` luôn đạt tại `n` nhỏ và tăng mạnh theo `d`:
  với `Y, k=1` tỉ số tối thiểu là 2 (d=1, n=2), 8 (d=2), 32 (d=3),
  367 (d=5), khoảng 1,2e4 (d=8); với `Z(3), k=3, d=8` tỉ số tối thiểu đã
  khoảng 2,9e10. Ngay tại đầu trái `n=2d`, cận tự nó nhỏ hơn 1 trong hầu
  hết các trường hợp (r=1, d=8: khoảng 9,7e-8), nên nội dung thật của cận
  là tăng trưởng siêu đa thức theo `n` với mọi `d`, không phải hằng số.
- **Trong các ví dụ cùng `r`, tích toàn `Y` là chậm nhất.** `YxY` (r=2) có
  tỉ số chùng tối thiểu nhỏ hơn hẳn `YxZ(1)` và `Z(1)xZ(1)` ở mọi `d>=2`
  (d=8, k=2: 6834 so với 4,9e5 và 1,3e6), và `YxYxY` chậm nhất trong ba họ
  r=3 đã kiểm. Điều này khớp với bức tranh `log p_n / n -> 0` cho `Y`
  (0,0908 tại n=600 và còn giảm) trong khi `Z(r)` tăng trưởng mũ với tốc độ
  `log alpha`, `alpha = (r + sqrt(r^2+4))/2`.
- **`k <= r` là biên thật đối với `Y` nhưng không đối với `Z(1)`.**
  `Delta^3 p_n` của `Y` âm tại 13 giá trị `n` lẻ, cuối cùng tại n=25
  (min -5); `Delta^4` âm tới n=67, `Delta^5` tới n=133, `Delta^6` tới
  n=227 — vùng âm kéo dài ra theo `k` dù cuối cùng cũng dương. Ngược lại
  `Delta^k p_n = F_{n-2k+1} > 0` với mọi `k` cho `Z(1)`. Tích hai họ r=1
  nằm ở giữa: `Delta^3` chỉ âm tại n=1, nhưng `Delta^4` còn âm tới
  n=13 (`YxY`), n=5 (`YxZ(1)`), n=3 (`Z(1)xZ(1)`).
- **Điều kiện ngoài đường chéo là điều kiện chịu lực.** Lớp hoàn chỉnh hai
  phía (complete bipartite giữa các hạng) với cỡ hạng 1,1,2,2,3,3,... thỏa
  điều kiện đường chéo của `DU-UD` với r=1 nhưng phần tử ngoài đường chéo
  bằng 1 thay vì 0; tăng trưởng chỉ tuyến tính và `Delta^2 p_n` luân phiên
  `+1,-1`, vi phạm cận ngay ở d=2. Ngược lại phân hoạch strict (phần phân
  biệt) thỏa điều kiện ngoài đường chéo (mọi phần tử ngoài đường chéo bằng
  0 ở các hạng đã kiểm) nhưng đường chéo nhận cả hai giá trị 0 và 1, và
  `Delta p_n = 0` tại nhiều `n`, vi phạm cận d=1. Cả hai nửa của đồng nhất
  thức đều cần.
- **Cắt cụt r=1 là duy nhất tới hạng 4, rồi rẽ nhánh.** Liệt kê mọi mở rộng
  một hạng thỏa `DU-UD=I`: từ một điểm, cắt cụt duy nhất tới hạng 4
  (cỡ hạng 1,1,2,3,5); hạng 5 có đúng 2 mở rộng, cỡ 7 (Young) và 8
  (Fibonacci); hạng 6 có 7 cắt cụt với các dãy cỡ
  (…,7,11) x3, (…,7,12), (…,8,12) x2, (…,8,13). Cỡ hạng tiếp theo không
  được quyết định bởi điều kiện vi phân: từ cắt cụt Young hạng 5 có 4 mở
  rộng cỡ 11,11,11,12; từ Fibonacci hạng 5 có 3 mở rộng cỡ 12,12,13.
  Hồ sơ bậc xuống của `Y` và `Z(1)` trùng nhau tới hạng 4 và tách ra ở
  hạng 5 (`Y`: {1:2, 2:5}; `Z(1)`: {1:5, 2:2, 3:1}).
- **Kiểm chứng cấu trúc:** `DU-UD=rI` đúng trên mọi cắt cụt đã dựng
  (Y tới hạng 9, Z(1) tới 10, Z(2) tới 8, Z(3) tới 7, YxY và YxZ(1) tới 7)
  và `sum_{x ở hạng n} e(x)^2 = r^n n!` đúng exact, trong đó `e(x)` là số
  chuỗi bão hòa từ hạng 0 tới `x`.
- **Chẩn đoán tăng trưởng:** `Delta p_n / p_n` của `Y` nhân `sqrt(n)` tăng
  dần về phía `pi/sqrt(6) = 1,2825` (1,063 tại n=50, 1,212 tại n=600);
  với `Z(r)`, `Delta p_n/p_n -> 1 - 1/alpha` exact ở độ chính xác hiển thị
  tại n=200.

## Giới hạn

- Chỉ abstract của arXiv:2612.38670 được đọc; định nghĩa `Delta^k` ở đây là
  sai phân lùi (diễn giải của lab), và chứng minh/phân tích hàm sinh của tác
  giả không được tái lập.
- Cận được kiểm trên các ví dụ cổ điển và tích của chúng, không phải trên
  mọi poset vi phân; độ chùng đo được không nói cận có sắc trên lớp đầy đủ
  hay không.
- Liệt kê mở rộng chỉ tới hạng 6 (backtracking trên tập con của hạng trên
  cùng; hạng 6 -> 7 của Young vượt ngân sách thời gian của lab).

## Chạy

```
python3 -m unittest discover -s tests   # 19 test
python3 -m benchmarks.bench             # 10 bảng, khoảng 48 giây
```

## English summary

Exact experiments on rank growth in differential posets, motivated by the
abstract of arXiv:2612.38670 (Nazir--Shah), which states
`Delta^k p_n >= r^d/(2^d d!) * C(n-d-1, d-1)` for `0<=k<=r`, `d>=1`,
`n>=2d`. Only the abstract was read; the proof is not reproduced. The lab
builds Young's lattice, the Fibonacci lattices Z(r) via Stanley's
reflection construction, and products, verifies `DU-UD=rI` and
`sum e(x)^2 = r^n n!` exactly on truncations, and measures the bound's
slack: zero violations on eight classical families up to n=200, but the
minimum slack ratio grows from 2 (Y, k=1, d=1) to about 1.2e4 (d=8) and
far beyond for Z(r), so on classical examples the bound's content is
super-polynomial growth rather than the constant. The condition `k<=r`
is a real boundary for Y (Delta^3 p_n is negative at 13 odd n, last at
n=25; Delta^6 up to n=227) but not for Z(1), where
`Delta^k p_n = F_{n-2k+1}`. Both halves of the operator identity are
load-bearing: complete-bipartite layers satisfy the diagonal condition
with linear growth and alternating Delta^2, while strict partitions
satisfy the off-diagonal condition with diagonal values {0,1} and
Delta p_n = 0 infinitely often in the checked range. Enumerating all
one-rank extensions shows r=1 truncations are unique through rank 4,
split into exactly two at rank 5 (sizes 7 = Young, 8 = Fibonacci), and
seven at rank 6; the next rank size is not forced by the differential
condition. Standard library only, exact integer/Fraction arithmetic.
