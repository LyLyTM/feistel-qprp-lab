# feistel-qprp-lab

Mô phỏng chính xác quy mô nhỏ **mạng Feistel cân bằng Luby–Rackoff** —
phân phối transcript cổ điển, advantage thích ứng, và thống kê đạo
hàm kiểu Simon đứng sau các tấn công lượng tử — theo Ritam Bhaumik,
*4-round (resp. 5-round) Luby-Rackoff Construction is--indeed--a qPRP
(resp. qSPRP)* ([arXiv:2612.31358](https://arxiv.org/abs/2612.31358v1),
nộp 18/12/2026). Kết quả chính của bài báo (từ abstract): 4 vòng
Feistel cân bằng đủ cho an toàn qPRP thích ứng với advantage tối đa
`1000(q+1)^3 / 2^(b/2)` (nửa khối `b` bit, `q` truy vấn chồng chập
thuận), 5 vòng đủ cho qSPRP với advantage tối đa `104 q^2 / 2^(b/2)`;
cả hai số vòng đều tối ưu, tức truy vấn chồng chập tốn đúng một vòng
Feistel bổ sung trong mỗi mô hình. Lab này **không** tái lập chứng
minh lượng tử; nó tính chính xác (bằng `Fraction`, thư viện chuẩn
thuần) các đại lượng bao quanh định lý ở nửa khối tí hon `b = 1, 2, 3`:

- phân phối chính xác của transcript truy vấn cổ điển (thuận, ngược,
  hoặc hỗn hợp) của Feistel `r` vòng với hàm vòng ngẫu nhiên độc lập,
  bằng DP trên trạng thái chung của mọi chuỗi truy vấn theo từng
  vòng — truy vấn ngược được mô hình hoá bằng cách liệt kê đầu vào
  chưa biết `v` và lọc `p(v) = block`, nên hàm vòng được chia sẻ đúng
  giữa truy vấn thuận và ngược;
- khoảng cách biến thiên toàn phần (TV) tới hoán vị ngẫu nhiên đều —
  advantage chính xác của bộ phân biệt cổ điển không thích ứng tốt
  nhất cho một tập truy vấn cố định — và advantage thích ứng tối ưu
  chính xác cho 2 truy vấn;
- thống kê đạo hàm `g(x) = L_r(x,0) xor L_r(x,1)`: ở `r = 3`, `g` có
  chu kỳ đúng `s1 = f1(0) xor f1(1)` (cơ chế tấn công Simon của
  Kuwakado–Morii); xác suất va chạm đạo hàm và phân phối lấy mẫu Simon
  kỳ vọng được tính chính xác, so với baseline hàm ngẫu nhiên và hoán
  vị ngẫu nhiên;
- vùng mà các cận advantage của bài báo hết vô nghĩa (vacuous).

## Phát hiện chính (số chính xác, quy mô nhỏ)

- **TV cổ điển giảm theo cặp vòng**: với `q = 2` truy vấn thuận,
  `b = 3`: TV theo `r = 1..6` là `503/504, 55/63, 55/504, 433/4032,
  433/32256, 3457/258048`. Bước `r = 2→3` và `4→5` chia TV cho đúng
  `N = 2^b` (tỉ lệ `0,125` ở `b = 3`, `0,25` ở `b = 2`), trong khi
  bước `3→4` và `5→6` gần như không giảm (tỉ lệ `0,984` và `0,998` ở
  `b = 3`). Vòng chẵn thêm vào hầu như không giúp gì cho truy vấn
  thuận thuần ở quy mô này — nó chỉ trả công khi có truy vấn ngược:
  transcript hỗn hợp `F+I` ở `b = 2` giảm `13/80 → 41/640` từ `r = 3`
  sang `r = 4`, và `F+F+I` giảm `107/320 → 1839/8960 → 7127/81920`.
- **Thích ứng không giúp gì ở 2 truy vấn**: advantage thích ứng tối
  ưu chính xác (truy vấn thứ hai chọn theo đáp án đầu, thuận hoặc
  ngược) bằng đúng TV không thích ứng của cặp truy vấn cố định, mọi
  `r = 1..6` ở `b = 2` (ví dụ `r = 3`: cả ba đều `11/60`). Chọn truy
  vấn thứ hai theo đáp án đầu không mua thêm advantage nào ở quy mô
  này.
- **Đạo hàm 3 vòng có chu kỳ thật, 4 vòng thì không còn**: xác suất
  va chạm `P[g(0) = g(1)]` ở `b = 2` theo `r = 1..6` là `1, 1, 5/8,
  127/256, 3245/8192, 89815/262144`, so baseline hoán vị ngẫu nhiên
  `17/65 ≈ 0,262` và hàm ngẫu nhiên `1/4`. Công thức đóng cho `r = 3`:
  `2/N + (1 − 2/N)/N` (va chạm chắc chắn khi `s1 ∈ {0, s}`); `r = 4`
  tính giải tích bằng cách điều kiện hoá trên `f2` (phương trình xor
  của `f3` tại bốn điểm): `1703/8192 ≈ 0,208` ở `b = 3` so baseline
  hoán vị ngẫu nhiên `23/183 ≈ 0,126` — vẫn còn tín hiệu đạo hàm ở
  4 vòng trong thống kê cổ điển này, dù chu kỳ đúng đã mất.
- **Simon nhìn thấy chu kỳ rất rõ**: `E[P(y = 0)]` của một mẫu Simon
  trên đạo hàm 3 vòng là `109/256 ≈ 0,426` ở `b = 3`, gần gấp đôi
  baseline hàm ngẫu nhiên `15/64 ≈ 0,234` và hoán vị ngẫu nhiên
  `43/183 ≈ 0,235`; công thức đóng `E[P(y)] = (N−2)(N−1)/N^3` cho
  `y ≠ 0` khớp liệt kê toàn bộ giá trị đại diện ở `b = 2, 3`. Nhưng
  `g` đúng 2-to-1 chỉ với xác suất `735/2048 ≈ 0,359` ở `b = 3` và
  `≈ 0,113` ở `b = 4` (va chạm phụ giữa các giá trị đại diện), nên
  dạng Simon sách giáo khoa 2-to-1 là trường hợp thiểu số — mẫu vẫn
  nằm trong `s1^⊥` bất kể va chạm phụ.
- **Va chạm nửa trái dao động quanh baseline**: hai truy vấn
  `(0,0), (1,0)` ở `b = 3`: xác suất nửa trái đầu ra bằng nhau là
  `1, 0, 1/8, 7/64, 57/512, 455/4096` theo `r = 1..6`, so baseline
  hoán vị ngẫu nhiên `1/9` — đúng `0` ở `r = 2`, đúng `1/N` ở `r = 3`,
  rồi dao động hội tụ về baseline từ hai phía.
- **Phân phối hoán vị toàn phần ở `b = 1`**: support đạt đủ 24 hoán
  vị từ `r = 3`, TV tới đều giảm đúng một nửa mỗi vòng từ `r = 2`:
  `1/3, 1/6, 1/12, 1/24, 1/48`.
- **Cận của bài báo cần nửa khối khá lớn mới có nghĩa**: cận qPRP
  `1000(q+1)^3/2^(b/2)` nhỏ hơn `1/2` lần đầu ở `b = 28` khi `q = 1`,
  `b = 62` khi `q = 100`, `b = 82` khi `q = 1000`; cận qSPRP
  `104 q^2/2^(b/2)` tương ứng ở `b = 16, 42, 56`. Ở `b = 64, q = 100`
  cận qPRP là `≈ 0,24` trong khi cận qSPRP là `≈ 2,4×10^-4` — hằng số
  và số mũ `q` của chứng minh 4 vòng lỏng hơn hẳn chứng minh 5 vòng,
  dù số vòng là tối ưu.

## Cách chạy

```bash
python3 -m unittest discover -s tests -v   # 26 test
python3 benchmarks/bench_feistel_qprp.py   # 15 bảng
```

Không cần cài đặt; thư viện chuẩn thuần, Python ≥ 3.10. DP transcript
khả thi ở `b = 2, q ≤ 4` và `b = 3, q = 2`; truy vấn hỗn hợp 4 câu ở
`b = 2` quá nặng cho DP hiện tại (trạng thái mang theo đáp án ngược
chưa biết) nên benchmark chỉ dùng hỗn hợp tối đa 3 câu.

## Cấu trúc

- `feistel_qprp_lab/core.py` — Feistel thuận/ngược, DP transcript
  chính xác (thuận/ngược/hỗn hợp), phân phối hoán vị ngẫu nhiên có
  trọng số `(M−k)!` cho truy vấn phụ thuộc, TV, advantage thích ứng
  2 truy vấn, đạo hàm Simon và công thức đóng, cận của bài báo.
- `tests/test_feistel_qprp.py` — đối chiếu DP với liệt kê toàn bộ bộ
  hàm vòng (thuận, ngược, hỗn hợp), công thức Simon với liệt kê giá
  trị đại diện, và các giá trị TV/va chạm đã biết.
- `benchmarks/bench_feistel_qprp.py` — 15 bảng số chính xác.

## Giới hạn và hướng tiếp

Số liệu ở `b ≤ 3` minh hoạ cơ chế, không phải bằng chứng tiệm cận;
cận của bài báo ở quy mô này đều vacuous. Hướng v0.2: advantage thích
ứng `q = 3` bằng DP cây quyết định trên transcript, đạo hàm kết hợp
thuận+ngược kiểu Ito cho 4 vòng, khoảng cách vết (trace distance)
Choi 1 truy vấn lượng tử ở `b = 2` bằng chéo hoá ma trận tự cài, và
DP transcript `b = 3, q = 3` bằng canonical hoá theo nhóm affine
chéo.

## English summary

Exact small-case laboratory around Bhaumik's result that 4-round
balanced Feistel is an adaptive qPRP and 5-round is a qSPRP
(arXiv:2612.31358). With exact rational arithmetic at half-block
sizes b = 1, 2, 3 it computes classical transcript distributions
(forward, inverse, and mixed queries, sharing round functions
correctly), total-variation distance to a random permutation,
optimal two-query adaptive advantage (which equals the
non-adaptive value at b = 2), the Simon derivative statistic behind
the 3-round quantum attack (exact period, collision probabilities,
and expected Simon sampling distribution versus random-function and
random-permutation baselines), and where the paper's advantage
bounds become non-vacuous. Standard library only; 26 tests and a
15-table benchmark.
