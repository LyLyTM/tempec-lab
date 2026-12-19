# tempec-lab — Duy trì edge cover trên đồ thị thời gian (TECS)

Mô phỏng quy mô đồ chơi của bài báo **Adamson, Mertzios & Spirakis,
"Maintaining Temporal Edge Covers"** (arXiv:2612.24346, nộp
15/12/2026).

Cho đồ thị thời gian gồm các snapshot G₁,…,G_T trên cùng tập đỉnh, một
**chuỗi edge cover thời gian** chọn edge cover C_t cho mỗi snapshot
(đỉnh cô lập được phép không phủ) và trả chi phí số lần **thêm cạnh**

```
cost(C) = |C₁| + Σ_{t≥2} |C_t \ C_{t−1}|.
```

Thêm cạnh thì tốn, bỏ cạnh thì miễn phí, cạnh biến mất khỏi snapshot
thì tự rời cover và xuất hiện lại phải trả lại. Khác hẳn edge cover
tĩnh (đa thức qua matching cực đại), bài báo chứng minh TECS
NP-complete ngay cả khi đồ thị nền là cây bán kính 3 (không PTAS),
nhưng có thuật toán tối ưu O(nT) cho path/cycle, xấp xỉ 2 tổng quát,
2 − 1/(2ℓ) bằng LP rounding (ℓ = độ dài active period dài nhất),
55/28 trên cây, và FPT theo k+ℓ / k+Δ (k = số đỉnh rẽ nhánh bậc ≥ 3).

Chìa khóa của mọi thuật toán: **chuẩn hóa theo active period**
(Lemma 1) — luôn có nghiệm tối ưu chọn trọn các khoảng tối đa mà một
cạnh liên tục hiện diện, nên bài toán thành set cover tối thiểu trên
các period, phủ mọi demand (v, t) với deg_{G_t}(v) > 0.

## Cài đặt những gì

- **Hai oracle độc lập**: branch-and-bound set cover trên period
  (rẽ nhánh theo demand ít lựa chọn nhất, cận dưới packing, memo) và
  DP trên họ edge cover từng snapshot; đối chiếu nhau trên 150
  instance. Chuẩn hóa Lemma 1 và period **forced** (một đầu mút chỉ
  có đúng cạnh đó tại một thời điểm trong period).
- **Path/cycle chính xác** (mục 2.1): period forced + vertex cover
  tối thiểu của đồ thị phụ J (đỉnh là period không forced, nối hai
  period kề nhau có cùng khoảng [s, z] — Lemma 2); thành phần của J
  là path/cycle nên DP tuyến tính.
- **Xấp xỉ 2** (Định lý 7): hợp các local cover tối thiểu từng đỉnh
  (greedy "demand sớm nhất chưa phủ, period kết thúc muộn nhất");
  local cover có trọng số chính xác bằng DP hậu tố.
- **LP rounding 2 − 1/(2ℓ)** (Định lý 8): simplex bảng giải LP phủ
  qua bài toán đối ngẫu, khôi phục x từ giá bóng (shadow price), rồi
  xử lý đỉnh theo thứ tự với trọng số 0 / 1 / 1 − x_a của bài báo;
  kiểm chứng cận |S| ≤ 2Z − Σx_a².
- **Tô màu cạnh 2 − 1/(Δ_U+1)** (Mệnh đề 12): tô màu greedy, mỗi lớp
  màu là matching, phủ chính xác từng thành phần (cặp đỉnh/đơn lẻ)
  bằng branch-and-bound, lấy lớp rẻ nhất.
- **Cây 55/28** (Định lý 10) dạng thực hành: danh sách local cover
  Lemma 9 sinh bằng multiplicative weights đúng cơ chế bài báo
  (trọng số 1 − p_a trên cạnh cha, d(C) = 12|C∩P| + 15|C∩N| +
  14|F∩C∩P|) nhưng cắt ngắn số vòng và họ so sánh chỉ gồm local cover
  tối thiểu theo bao hàm; sao hoàn thiện greedy tại tâm, thử cả hai
  parity độ sâu. Slack của bất đẳng thức Lemma 9 tính **chính xác**
  trên mọi local cover C bằng một lần weighted local cover.
- **Hai họ chứng nhân dựng tường minh**: họ local-exchange của
  Định lý 13 (hợp local cover tối thiểu có tỉ lệ → 2 và mọi nghiệm
  đưa vào ≤ b period mới đều đắt hơn) và quy giản Max-3SAT trên cây
  bán kính 3 của Định lý 4 với đẳng thức OPT = 9q + 3M − s*.
- **Baseline + cận dưới**: tối ưu từng snapshot, giữ-và-sửa,
  maximal matching, greedy set cover trên period, local search
  1-exchange; cận dưới LP / nửa tổng local minima / forced / cover
  tĩnh lớn nhất. Leo đồi đối kháng lật trạng thái hoạt động của cạnh.

## Phát hiện chính (benchmark 15 bảng, ~19 giây)

- **LP gần như nguyên ở quy mô đồ chơi**: OPT/Z trung bình 1,000 trên
  cây/lưới và 1,002 trên đồ thị tổng quát (max 1,034); LP rounding
  chạm **đúng tối ưu trong mọi instance** đã thử (tỉ lệ 1,000), trong
  khi cận lý thuyết 2 − 1/(2ℓ) vẫn ở 1,88–1,95. Khoảng cách thật
  nằm ở họ đối kháng, không nằm ở instance ngẫu nhiên.
- **Hợp local cover: hiền trên ngẫu nhiên, cứng đầu ở cực trị.** Tỉ
  lệ trung bình 1,00–1,09 theo họ đồ thị nền (max 1,25), nhưng leo
  đồi đối kháng (80 bước lật) đẩy lên 1,20–1,55, và họ Định lý 13 cho tỉ lệ đúng
  công thức (nr+2)/(n(r+1)/2+2): 1,27 tại r=2, 1,63 tại r=5, 1,80
  tại r=10, tiến về 2. Rào cản exchange là thật và sắc: dùng đúng
  h = 1, 2 hay 3 period matching đều cho chi phí **B+1** (không hơn
  không kém) trên cả hai họ circulant đã thử — bước nhảy đầu tiên
  đã phải trả giá, đúng như chứng minh |W| > h.
- **Tối ưu từng snapshot là bẫy đắt nhất**: tỉ lệ trung bình 1,23,
  leo đồi đối kháng đẩy tới 1,83–2,25 lần tối ưu — myopia theo snapshot
  tệ hơn hẳn mọi thuật toán nhìn theo period (greedy period 1,01,
  union+1-exchange 1,01, LP rounding 1,00, tô màu cạnh 1,04–1,06 so
  cận 1,80–1,85). Maximal matching từng snapshot 1,42.
- **Quy giản cây bán kính 3 đúng tuyệt đối**: OPT = 9q + 3M − s* khớp
  oracle 20/20 công thức ngẫu nhiên q = 3..6, và số nút
  branch-and-bound phình theo q (trung bình 520 → 941 → 3.537 →
  17.480) — độ cứng NP hiện rõ ngay ở quy mô đồ chơi, trong khi
  instance ngẫu nhiên cùng cỡ chỉ tốn vài chục nút.
- **Period forced quyết định gần hết đáp án trên cấu trúc thưa**:
  forced/OPT = 0,98 trên path/cây, 0,90 lưới, 0,76 đồ thị tổng
  quát; phần không forced của path/cycle chỉ còn ~15–19% số period
  nên thuật toán J chạy 0,1 ms tại n=12 và ~114–117 ms tại n=200, T=80.
- **Lemma 9 không cần danh sách khổng lồ của chứng minh**: slack
  trung bình đã âm (−0,49 đến −0,70, max −0,07) ngay từ 5 vòng MWU,
  và thuật toán sao trên cây đạt tỉ lệ 1,01–1,02 (max 1,08) so mốc
  55/28 ≈ 1,96, gần như không nhạy với số vòng 5/20/60.
- **Giá trị của việc nhìn xuyên thời gian**: OPT chỉ bằng 0,75 tổng
  các cover tĩnh tối thiểu khi cạnh thưa (p=0,3) và 0,18 khi cạnh
  dày (p=0,9, period dài trung bình 5,09) — càng bền, việc duy trì
  càng rẻ so với làm lại từ đầu mỗi snapshot. Chuẩn hóa Lemma 1 tự
  nó tiết kiệm trung bình 0,46 lần thêm cạnh trên chuỗi maximal
  matching (dương ở 53/150 instance, max 5).
- **Local cover tối thiểu không duy nhất nhưng ít**: trung bình 1,7
  lựa chọn/đỉnh (max 12), và hợp ngẫu nhiên các lựa chọn dao động
  chi phí trung bình 1,4 (max 4) — đúng chỗ thuật toán cây 55/28
  khai thác bằng danh sách nhiều ứng viên.

## Chạy

```bash
python3 -m unittest discover -s tests   # 26 test
python3 benchmarks/bench_tempec.py      # 15 bảng benchmark
```

Python thuần ≥ 3.10, không phụ thuộc ngoài.

## Giới hạn / hướng tiếp (v0.2)

- Danh sách Lemma 9 cắt ngắn (bước MWU lớn, họ so sánh tối thiểu
  theo bao hàm) thay cho R khổng lồ và sweep DP trên mọi local cover
  của bài báo; chưa cài exact pairs/triples cho tâm ≤ 2 con.
- Chưa cài quy giản lưới 3×4n (Định lý 5), thuật toán FPT k+ℓ/k+Δ,
  và cận set-cover 1,87 cho period thuộc ≤ 6 demand (Mệnh đề 11).
- LP giải bằng simplex số thực; chưa kiểm chứng nghiệm cơ sở tối ưu
  (support ≤ số demand) mà bước Cauchy–Schwarz của bài báo cần.

---

*English summary: toy-scale simulation of Adamson–Mertzios–Spirakis,
"Maintaining Temporal Edge Covers" (arXiv:2612.24346). Pure-Python
exact oracles (period set-cover B&B and per-snapshot DP), the O(nT)
path/cycle algorithm via the auxiliary graph J, the 2-approximation
by union of minimum local covers, LP rounding with ratio
2 − 1/(2ℓ), the edge-colouring (2 − 1/(Δ_U+1))-approximation, a
practical truncated-MWU version of the 55/28 tree approximation, and
explicit Theorem 13 / Theorem 4 witness families whose cost
identities are checked against the oracle. Headline findings: the
covering LP is essentially integral at toy scale (LP rounding hits
the optimum on every random instance), per-snapshot optimisation is
the expensive trap (up to 2.25× under adversarial hill climbing), and
the local-exchange barrier is exactly B+1 for h = 1..3 introduced
matching periods.*
