# wosmatch-lab — ghép nối online ngẫu nhiên có trọng số, chính xác quy mô nhỏ

Mô phỏng chính xác quy mô nhỏ cơ chế của **(Almost) Tight Bounds for
Weighted Online Stochastic Matching**
([arXiv:2612.35387](https://arxiv.org/abs/2612.35387), nộp 21/12/2026).
Chỉ đọc abstract nên đây là **tái dựng tường minh**, không phải tái lập
bài báo: đỉnh offline biết trước, đỉnh online đến theo thời gian với
loại rút độc lập, phải ghép ngay khi đến; *free disposal* cho phép một
đỉnh offline thay ghép cũ bằng ghép nặng hơn, không có disposal thì
mọi ghép là cuối cùng. Abstract công bố tỉ lệ cạnh tranh tối ưu
`1 - e^{1-e} ≈ 0,8206` với free disposal và `0,7002–0,70147` khi không
thay thế (giới hạn Poisson/i.i.d. khi số lượt đến lớn; số liệu tác giả
công bố, chưa tái lập). Mọi số ở đây đều chính xác (`Fraction`, DP
trạng thái ghép cho chính sách online tối ưu, vét cạn tập con lượt đến
cho optimum offline), thư viện chuẩn thuần.

## Mô hình

- `n` đỉnh offline; mỗi khe thời gian `i` độc lập sinh một lượt đến với
  xác suất hữu tỉ `p_i` và vector trọng số biết trước `w_i` trên các
  đỉnh offline. Đến thì ghép ngay vào một đỉnh offline hoặc bỏ.
- Hai chế độ: `free` (thay ghép cũ bằng ghép nặng hơn được; trạng thái
  DP là trọng số ghép hiện tại từng đỉnh) và `final` (ghép là chốt;
  trạng thái DP là mặt nạ đỉnh đã dùng). Chính sách online tối ưu bằng
  DP chính xác; optimum offline kỳ vọng bằng liệt kê mọi tập con lượt
  đến + matching trọng số lớn nhất vét cạn.
- Chính sách đối chứng: greedy theo gain tức thời, greedy theo trọng số
  thô, balance (chọn đỉnh có tiềm năng tương lai nhỏ nhất, kiểu
  ranking), threshold `tau` (chỉ nhận khi trọng số đạt `tau` lần trọng
  số tương lai tốt nhất), ngẫu nhiên đều, và chính sách tối ưu theo
  phân phối *tin* (để đo lỗi ước lượng).
- Cận trên cho optimum offline: fluid LP (simplex `Fraction`, quy tắc
  Bland), tổng kỳ vọng max theo từng đỉnh offline, tổng `p_i * max w_i`.
- Luật đến tương quan: DP trên lịch sử lượt đến với xác suất điều kiện
  từ danh sách kịch bản — cùng biên phân phối, tương quan khác nhau.

## Phát hiện chính (benchmark 8 bảng, ~10 giây)

- **Instance hữu hạn nhỏ phá cả hai mốc tiệm cận — theo hai hướng.**
  Một đỉnh offline, lượt nhẹ `w=1` chắc chắn rồi lượt nặng `W` với xác
  suất `1/W`: free disposal đạt tỉ lệ đúng 1,0000 mọi `W` (nhận nhẹ,
  thay khi nặng đến), còn không thay thế tỉ lệ `0,667 -> 0,571 ->
  0,526 -> 0,503` khi `W = 2, 4, 10, 100`, tiến về `1/2` — dưới xa
  mốc `0,7002` của abstract. Ngược lại census 600 instance ngẫu nhiên
  `n=2–3` tỉ lệ tối ưu free thấp nhất chỉ `0,8926`, trên mốc `0,8206`.
  Cả hai đều nhất quán: các hằng số của bài báo là giới hạn khi số
  lượt đến lớn, không phải bảo đảm cho từng instance hữu hạn.
- **Free disposal vô dụng khi trọng số đơn vị, và giá trị của nó tăng
  theo độ lệch trọng số.** Trọng số `{0,1}`: tối ưu free bằng đúng tối
  ưu final trên mọi instance thử (thay thế đòi nặng *hơn hẳn*). Census
  trọng số lệch: khoảng free−final dương ở 64,2% instance, trung vị
  `0,0130`, tối đa `0,2846`. Họ light-rồi-heavy nhắm đích `W=8, p=1/2`:
  free `0,9714` so final `0,9143`.
- **Greedy sụp dần khi stream dài ra, chính sách tối ưu thì ngược
  lại.** Loại lặp lại (nhẹ chung `p=1/2`, nặng nhắm đích `W=4` mỗi
  phía `p=1/4`): vòng 1→4, tối ưu final tăng `0,8101 -> 0,9059`, tối
  ưu free `0,9620 -> 0,9952`, nhưng greedy-final tụt `0,8101 ->
  0,6427` — greedy nhận mọi lượt nhẹ sớm và tự khóa mình khỏi lượt
  nặng. Census: greedy bằng tối ưu chỉ ở 20,3% instance (final) và
  51,7% (free); tỉ lệ trung vị greedy-final `0,8613` so tối ưu
  `0,9803`.
- **Threshold là tối ưu cho final nhưng tự hại dưới free disposal.**
  Cùng họ lặp 3 vòng: `tau >= 1/2` đạt đúng tối ưu final `0,8732`
  (từ chối lượt nhẹ, chờ nặng), nhưng dưới free disposal chính
  threshold đó kéo tỉ lệ từ `0,9896` xuống `0,8732` — từ chối lượt nhẹ
  là vô ích khi thay thế miễn phí. Chính sách đúng phụ thuộc chế độ,
  không chuyển giao được.
- **Balance/ranking không phải thuốc chữa.** Bẫy tường minh `(5,5)`
  rồi `(5,0)`: greedy lấy 5, balance và tối ưu lấy 10. Nhưng trên
  census, balance-final tốt hơn greedy ở 22,0% instance và tệ hơn ở
  35,0% (trung vị `0,8378` so `0,8613`) — giữ đỉnh linh hoạt chỉ thắng
  khi tương lai thật sự cần đỉnh đó.
- **Thứ tự đến đổi tỉ lệ final, không đổi free (ở họ này).** Cùng đa
  tập khe {nặng A, nặng B, nhẹ, nhẹ}: nặng-trước final `1,0000`,
  nhẹ-trước `0,8000`, xen kẽ `0,9000`; free luôn `1,0000`, optimum
  offline không đổi `5,0`. Bất định về *khi nào* nặng đến là toàn bộ
  khó khăn của chế độ final ở đây.
- **Tương quan cùng biên đổi cả optimum lẫn tỉ lệ.** Ba khe biên
  `p=1/2` (nhẹ chung, nặng hai phía): độc lập offline `4,375` tỉ lệ
  final `0,9143`; tương quan âm offline `4,500` tỉ lệ `0,8889`;
  all-or-nothing offline `4,000` tỉ lệ `1,0000` (biết lượt đầu là biết
  tất cả); ghép cặp offline `4,500` tỉ lệ `1,0000`. Giả định độc lập
  của mô hình không phải chi tiết kỹ thuật — nó nằm giữa hai cực.
- **Lỗi ước lượng xác suất: final mong manh, free miễn nhiễm.** Thật:
  nhẹ 1 chắc chắn, nặng 4 với `p=1/2`. Chính sách tối ưu theo `p_hat`
  đánh giá thấp (`<= 0,20`) nhận lượt nhẹ và mất nửa giá trị final
  (`1,0` so tối ưu `2,0`); dưới free disposal mọi `p_hat` đều đạt
  đúng tối ưu `2,5` vì nhận-rồi-thay không cần dự báo.
- **Cận fluid LP chặt đáng ngạc nhiên ở quy mô nhỏ.** Census: LP /
  offline trung vị `1,0346`, trung bình `1,0437`, bằng đúng 1 ở ít
  nhất 10% instance; cận max-theo-đỉnh trung vị `1,0667`, cận
  max-theo-lượt `1,2364`. Khoảng LP−online chủ yếu là giá của tính
  online, không phải lỏng của LP.
- **Tỉ lệ final không đơn điệu theo độ lệch trọng số.** Light chắc
  chắn rồi heavy nhắm đích `p=1/4`: `W=1..8` tỉ lệ final
  `0,8696 -> 0,7742 -> 0,7179 -> 0,6809 -> 0,8101` — lệch vừa đủ làm
  quyết định nhận/chờ khó nhất; nặng hẳn thì chờ là rõ ràng đúng.
  Free tăng đơn điệu `0,8696 -> 0,9620` trên cùng dãy.

## Chạy

```bash
python3 -m unittest discover -s tests   # 16 test
python3 -m benchmarks.bench             # 8 bảng
```

## English summary

Exact small-scale simulation of weighted online stochastic matching
(arXiv:2612.35387, abstract only — an explicit reconstruction, not a
reproduction). Offline vertices are known; online vertices arrive in
independent slots with rational probabilities and known weight vectors
and must be matched immediately, either with free disposal (replace a
match by a heavier one) or with final matches. The optimal online
policy is computed exactly by DP over the matching state, the expected
offline optimum by enumerating arrival subsets, all in `Fraction`
arithmetic, standard library only. Findings: finite instances break
both asymptotic constants of the abstract in opposite directions
(one offline vertex drives the no-disposal ratio to 1/2, while a
600-instance random census never drops the free-disposal ratio below
0.8926); free disposal is worthless under unit weights and grows with
weight spread; greedy deteriorates as the arrival stream lengthens
(0.8101 -> 0.6427) while the optimal policy improves; a threshold
policy optimal without disposal actively harms with free disposal;
arrival order and correlation at fixed marginals move the
no-disposal ratio but not the free-disposal one in the families
tested; probability misestimation halves the no-disposal value and
leaves free disposal untouched; the fluid LP bound is within ~3.5%
of the offline optimum at the median.
