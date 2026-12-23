# localcausal-lab

Phòng thí nghiệm chính xác (exact, `Fraction`) về **khám phá nhân quả cục bộ
khi đồng thời có chu trình và biến ẩn**: vùng cục bộ quanh một biến đích cần
rộng tới đâu để khớp khám phá toàn cục, và chu trình/biến ẩn phá vỡ khả năng
tách (separability) cùng quy tắc định hướng v-structure ra sao.

Cảm hứng từ bài *Local Constraint-Based Causal Discovery in the Presence of
Cycles and Latent Variables* (arXiv:2612.36205, nộp 22/12/2026). Lab chỉ đọc
abstract nên **không** tái lập thuật toán, định nghĩa vùng cục bộ hay chứng
minh sound/complete của tác giả; mô hình dưới đây do lab tự định nghĩa tường
minh và mọi số liệu đều tự đo.

## Mô hình của lab

- SCM tuyến tính `X = B·X + ε`, nhiễu độc lập phương sai 1, hệ số hữu tỉ,
  `B` có thể có chu trình miễn `(I−B)` khả nghịch; biến ẩn là cha chung của
  một cặp biến quan sát.
- Hiệp phương sai quan sát tính exact bằng `Fraction`; độc lập có điều kiện
  `X ⊥ Y | S` quyết định bởi hiệp phương sai riêng phần **bằng 0 đúng**.
- Khám phá = pha skeleton kiểu PC (tập điều kiện giới hạn trong kề hiện tại,
  theo tầng ổn định) + quy tắc v-structure cho bộ ba không chắn.
- "Kề thật" = cạnh trực tiếp một trong hai chiều hoặc chung cha ẩn.
  "Vùng cục bộ" = bóng bán kính `r` quanh biến đích trong đồ thị kề thật
  (vùng oracle, để tách hiệu ứng bán kính khỏi bài toán ước lượng vùng).

## Phát hiện chính (benchmark 8 bảng, ~47 giây)

- **Bán kính 1 rẻ nhưng sai, bán kính 2 gần đúng, bán kính 3 đúng nhưng hết
  rẻ khi dày.** n=8 thưa (p=0,15): r=1 chỉ tốn 7,2% số truy vấn CI của toàn
  cục nhưng lệch cạnh đích ở 41/120 đồ thị; r=2 khớp toàn cục 120/120 với
  59,4% truy vấn; r=3 khớp 120/120 ở 88,6%. n=8 dày (p=0,30): r=1 lệch
  98/120, r=2 còn lệch 5/120 (87,9% truy vấn), r=3 khớp hết nhưng tốn
  99,6% — tiết kiệm cục bộ biến mất khi đồ thị dày. n=10 thưa: r=2 khớp
  120/120 với 54,4% truy vấn.
- **Chu trình là thủ phạm chính phá separability, không phải biến ẩn.**
  Census n=6: cặp không kề mà không tập điều kiện nào tách được là 0% ở DAG,
  0,7% ở DAG+biến ẩn, **14,9% khi có chu trình**, 20,0% chu trình+biến ẩn.
  Skeleton dương tính giả gần như đúng bằng số cặp không tách được này
  (191 so 191 ở chế độ chu trình+biến ẩn) — giới hạn nhận diện, không phải
  lỗi thuật toán: cục bộ và toàn cục cùng "sai" so với đồ thị thật theo cùng
  một cách.
- **Feedback phá separability ngay ở độ mạnh bất kỳ.** Collider `0→2←1`:
  0⊥1 biên. Thêm cạnh feedback `2→0` hệ số `t>0` nhỏ tùy ý: không còn tập
  điều kiện nào tách 0 khỏi 1, trong khi hiệp phương sai riêng phần
  `pcov(0,1|2) = −6/49` **bất biến đúng** theo `t` — tín hiệu điều kiện không
  đổi, chỉ tính tách được biến mất.
- **Định hướng v-structure sụp theo chế độ:** tỉ lệ v-structure có cả hai
  đầu mũi tên thật sự chĩa vào nút giữa là 100% (DAG) → 96,1% (DAG+biến ẩn)
  → 76,8% (chu trình) → **67,7% (chu trình+biến ẩn)**.
- **Tập tách tối thiểu thường lớn:** 60,5% cặp không tách được; trong số
  tách được, cần |S|≥2 ở khoảng 40%. Trần điều kiện cap=2 còn lệch
  1,21 cạnh/đồ thị so với không trần, cap=3 lệch 0,29, cap=4 lệch 0,04 —
  trong khi truy vấn tăng 39 → 403 → 543 → 588.
- **Hủy chính xác (cancellation) làm cạnh thật vô hình:** cạnh trực tiếp
  `c=−2/15` cộng cha ẩn hủy đúng hiệp phương sai biên; lệch `ε` khỏi điểm
  hủy cho cov `= 5ε/4` tuyến tính đúng, tương quan riêng phần bình phương
  ~ε². Ngưỡng CI thực tế `τ²=10⁻⁴` đã làm lệch 2,17 cạnh/đồ thị so với
  oracle exact — tín hiệu yếu phổ biến hơn nhiều so với trực giác.
- **Ước lượng vùng bằng sàng lọc phụ thuộc biên gần như không tiết kiệm:**
  vùng sàng lọc chiếm 6,54/8 biến, tốn 92% truy vấn toàn cục, lệch
  0,04 cạnh đích/đồ thị; bóng oracle r=2 lệch 0,01 với 74% truy vấn.
  Chu trình làm phụ thuộc biên lan khắp đồ thị nên sàng lọc biên không
  khoanh được vùng nhỏ.
- Motif nền: chuỗi tách bằng nút giữa; cha ẩn không tách được; chu trình
  vuông `0→1→2→3→0` cặp đối diện chỉ tách bằng **cả hai** nút kề `{1,3}`.

## Chạy

```bash
python3 -m unittest discover -s tests   # 22 test
python3 -m benchmarks.bench             # 8 bảng, ~47 giây
```

Chỉ dùng thư viện chuẩn Python 3.

## Giới hạn

Vùng cục bộ là oracle (biết đồ thị kề thật) trừ bảng sàng lọc; chưa đọc toàn
văn nên chưa đối chiếu định nghĩa vùng/điều kiện soundness của tác giả; SCM
tuyến tính Gaussian, hệ số ngẫu nhiên từ một tập hữu tỉ cố định nên tỉ lệ
hủy chính xác (~1–2% cạnh kề tách được) phụ thuộc tập hệ số; chưa có
orientation rule đầy đủ kiểu FCI (possible-d-sep, quy tắc Meek), chưa xét
mẫu hữu hạn thật (chỉ ngưỡng tương quan riêng phần), đồ thị nhỏ n≤10.

## English summary

Exact (`Fraction`) lab on local causal discovery with cycles and latent
variables, inspired by arXiv:2612.36205 (abstract only; the authors'
algorithm is not reproduced). Linear SCMs with rational coefficients, exact
partial-covariance CI oracle, PC-style skeleton + v-structure rule, oracle
local balls around a target. Findings: radius-1 regions cost 4–11% of global
CI queries but disagree with global discovery on 29–82% of graphs; radius 2
matches globally on sparse graphs at ~54–59% of queries, radius 3 always
matches in the census but saves nothing on dense graphs (99.6%). Cycles —
not latents — destroy separability: nonadjacent-but-inseparable pairs are
0% (DAG), 0.7% (DAG+latent), 14.9% (cycles), 20.0% (cycles+latent), and
skeleton false positives equal that count. Any nonzero feedback edge makes
a collider pair inseparable while `pcov(0,1|2)` stays exactly invariant.
V-structure arrowhead accuracy falls 100% → 67.7% from DAG to
cycles+latents. Exact cancellation hides true edges with signal linear in
the offset; a practical CI threshold already moves ~2.2 edges/graph.
