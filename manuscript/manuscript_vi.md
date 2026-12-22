# Tôpô khối và chỉnh lưu nhiệt phi tuyến trong một chuỗi phonon lấy cảm hứng từ mô hình SSH: Một nghiên cứu kiểm chứng phê phán

**Tác giả:** Nguyen Dinh Trong Khang

**Cơ quan:** Nghiên cứu viên độc lập, Thành phố Hồ Chí Minh, Việt Nam

**Tác giả liên hệ:** nguyendinhtrongkhang2212@gmail.com

**Trạng thái bản thảo:** được soạn từ mốc lưu trữ `bc7435a` của kho mã; không có mô phỏng mới nào được chạy cho bản thảo này.

***

## Tóm tắt

Chúng tôi kiểm tra liệu tôpô phonon trong khối có đóng góp độc lập vào chỉnh lưu nhiệt phi tuyến trong một chuỗi khối lượng–lò xo cổ điển một chiều hay không. Siêu mạng đồng vị nhị phân (BISL) ánh xạ chính xác sang mô hình Su–Schrieffer–Heeger (SSH), và pha tôpô của nó hỗ trợ một mode định xứ tại biên nằm trong vùng cấm của khối. Chúng tôi phân tích lại các mô phỏng Pha I–VI của hệ này và của một biến thể SSH cơ học có khối lượng đồng nhất, dùng động lực phân tử không cân bằng với các bể Langevin và tính phi điều hòa tại nút hoặc trên liên kết. Ánh xạ SSH và phân loại theo số vòng được kiểm chứng. Tuy nhiên, ở kích thước chuỗi dùng cho chỉnh lưu, $N = 20$, chuỗi hữu hạn có một mode trong vùng cấm ở cả trật tự khối lượng tôpô lẫn tầm thường; chỉ vị trí của nó là khác nhau. Đường cơ sở sạch cho các ước lượng điểm chỉnh lưu nhỏ 1–2% ($R_{\mathrm{s,topo}} = -0.0116 \pm 0.0074$ và $R_{\mathrm{s,triv,mirror}} = +0.0184 \pm 0.0095$); cả hai đều tương thích với 0 ở mức xấp xỉ 95%. Dùng giả thuyết không đối xứng gương đúng, đối chiếu đường cơ sở là $R_{\mathrm{s,topo}} + R_{\mathrm{s,triv,mirror}} = +0.0067 \pm 0.0121$, nhất quán với 0; hiệu có dấu cùng thiên áp $-0.0300 \pm 0.0121$ không phải phép kiểm tra gương. Một hiệu ứng đối chứng lớn đã báo cáo trước đây, $\Delta R = R_{\mathrm{s,topo}} - R_{\mathrm{s,primary}} = -0.1769 \pm 0.0051$, bị chứng minh là có yếu tố gây nhiễu: cấu hình đối chứng thay đổi khối lượng đầu mút, thêm ghim biên, và giảm lực quân phương phi tuyến tại biên từ $23.77$ xuống $0.966\text{--}1.43$. Dưới bốn cách chuẩn hóa tính phi điều hòa liên kết theo từng hệ, chỉnh lưu $+0.1843 \pm 0.0068$ của đối chứng giảm xuống $-0.0085$ đến $-0.0246$, trong khi chuỗi tôpô thay đổi từ $-0.0106 \pm 0.0087$ thành $+0.0086$ đến $+0.0205$. Trong chuỗi SSH cơ học, mất trật tự bảo toàn tính chiral bảo vệ tần số và độ định xứ của mode biên tuyến tính, nhưng chỉnh lưu vẫn suy giảm xuống $-0.0125 \pm 0.0120$ tại cường độ mất trật tự $0.6$; mất trật tự tại nút giữ $-0.0573 \pm 0.0175$. Tinh chỉnh bước thời gian cho sai số dư công chính xác rời rạc của bể điều nhiệt từ $0.0501\%$ ở $\Delta t = 0.05$ xuống $0.000745\%$ ở $\Delta t = 0.00625$, với chỉnh lưu ổn định. Vì vậy dữ liệu hiện có chưa xác lập một đóng góp độc lập của tôpô khối. Phép kiểm tra quyết định cần một cấu hình đối chứng khớp cả phổ ở hai đầu lẫn phân bố lực phi tuyến tại biên.

**Từ khóa:** phonon tôpô; mô hình Su–Schrieffer–Heeger; chỉnh lưu nhiệt; động lực phân tử không cân bằng; tính phi điều hòa; mất trật tự; kiểm chứng số học

***

## 1. Giới thiệu và tổng quan tài liệu

Chỉnh lưu nhiệt là sự dẫn nhiệt bất đối xứng khi đảo chiều thiên áp nhiệt độ. Trong các mạng tinh thể cổ điển, hiện tượng này cần cả tính bất đối xứng lẫn tính phi tuyến; một chuỗi điều hòa với các bể đối xứng thỏa mãn tính tương hỗ và có chỉnh lưu bằng 0. Các nghiên cứu nền tảng đã đề xuất những mô hình mạng phi tuyến cho bộ chỉnh lưu nhiệt và diode nhiệt [11,12]. Các bài tổng quan về thiết bị phonon và dẫn nhiệt trong hệ thấp chiều mô tả nhiều con đường dẫn tới chỉnh lưu, gồm biến thiên khối lượng, tiếp xúc bất đối xứng, mặt phân cách và thế phi tuyến [7–9]. Phần lớn cơ chế được đề xuất là bất đối xứng ở biên hoặc trong khối, không gắn với một bất biến tôpô.

Phonon học tôpô bổ sung một khái niệm khác: một bất biến vùng năng lượng trong khối có thể buộc phải có các mode định xứ tại biên nằm trong vùng cấm [4–6]. Mô hình SSH một chiều là ví dụ đơn giản nhất. Su, Schrieffer và Heeger đưa ra chuỗi liên kết đôi (dimerized) trong gần đúng liên kết chặt để mô tả polyacetylene [2,3]. Trong mô hình SSH, Hamiltonian Bloch có đối xứng chiral, và một số vòng khác 0 phân tách hai kiểu dimer hóa. Một chuỗi nửa vô hạn ở pha không tầm thường có một trạng thái biên năng lượng bằng 0. Tương ứng khối–biên này được tổng quan trong các tài liệu [4,5]. Tương tự phonon thay biên độ tại nút điện tử bằng chuyển vị có trọng số khối lượng và thay tích nhảy (hopping) bằng nghịch đảo khối lượng hoặc hằng số lò xo [6].

Alseiari và Hilke nghiên cứu chỉnh lưu nhiệt trong một BISL và chỉ ra rằng các mode biến dạng khác 0 của nó ánh xạ chính xác sang một chuỗi SSH [1]. Họ báo cáo chỉnh lưu cỡ vài phần trăm ở $N = 20$ và độ lớn dòng lớn hơn khi đặt bể lạnh ở phía có trạng thái biên. Quan sát đó là một điểm khởi đầu hữu ích, nhưng tự nó không phân tách được hai cơ chế. Một mode định xứ tại biên làm thay đổi mật độ trạng thái cục bộ và lực phi tuyến tại tiếp xúc. Một bất biến tôpô trong khối cũng có thể làm thay đổi phổ hoặc đáp ứng với mất trật tự. Với một chuỗi hữu hạn, cách kết thúc và tôpô không độc lập với nhau: số lượng và vị trí của các mode biên phụ thuộc cả vào pha khối lẫn vào cách chuỗi kết thúc.

Sự phân biệt này là câu hỏi trọng tâm của công trình này. Chúng tôi hỏi liệu dữ liệu Pha I–VI hiện có có ủng hộ luận điểm rằng tôpô khối đóng góp độc lập vào chỉnh lưu nhiệt phi tuyến hay không. Chúng tôi không mở rộng chiến dịch mô phỏng. Thay vào đó, chúng tôi kiểm toán mô hình, cách dựng cấu hình đối chứng, chuẩn hóa tính phi điều hòa, mô hình mất trật tự và kiểm chứng số học. Các kết quả chính là:

1. Ánh xạ BISL–SSH, số vòng và phân loại trạng thái biên được kiểm chứng. Tuy nhiên, ở $N = 20$, cả hai trật tự khối lượng đều có một mode trong vùng cấm, nên đường cơ sở sạch không thể tách tôpô khối khỏi cách kết thúc biên.
2. Cấu hình đối chứng gương ở Pha II tương thích với 0 dưới giả thuyết không đối xứng gương đúng. Đối chiếu được trích dẫn trước đây dùng độ lớn chỉnh lưu không dấu và không nêu rõ quy ước.
3. Hiệu ứng đối chứng lớn ở Pha III không phải là hiệu ứng tôpô. Cấu hình đối chứng thay đổi khối lượng đầu mút, thêm ghim biên mạnh, và làm thay đổi mạnh mật độ trạng thái biên cùng lực phi tuyến tại biên.
4. Kết quả Pha IV phụ thuộc vào cách chuẩn hóa tính phi điều hòa liên kết. Không có cách chuẩn hóa đơn lẻ nào khớp cả hai hệ, và chỉnh lưu lớn của đối chứng biến mất dưới cả bốn cách chuẩn hóa được thử.
5. Trong chuỗi SSH cơ học ở Pha V, việc mất trật tự bảo toàn tính chiral bảo vệ mode biên tuyến tính không suy ra việc bảo vệ chỉnh lưu phi tuyến. Mô hình cũng có những khác biệt quan trọng so với BISL và số hạng bậc bốn tại nút của nó phá vỡ đối xứng chiral trong động lực học.
6. Tinh chỉnh bước thời gian ở Pha VI và cân bằng công chính xác rời rạc của bể điều nhiệt kiểm chứng giao thức số. Sai số dư công chính xác giảm gần như tuyến tính theo bước thời gian, và chỉnh lưu được báo cáo ổn định trong sai số thống kê.

Bản thảo được tổ chức như sau. Mục 2 định nghĩa các mô hình và các đại lượng quan sát. Mục 3 mô tả phương pháp số và những khác biệt giữa giao thức của các pha. Mục 4 trình bày các kết quả sau kiểm toán. Mục 5 tổng hợp những gì đã được kiểm chứng, những gì là diễn giải và những gì còn chưa giải quyết. Mục 6 liệt kê các hạn chế, và Mục 7 kết luận.

***

## 2. Mô hình vật lý và khung lý thuyết

### 2.1 Chuỗi dao động tử cổ điển

Mọi đại lượng đều không thứ nguyên. Chúng tôi đặt hằng số Boltzmann $k_{\mathrm{B}} = 1$ và dùng khối lượng, hằng số lò xo và nhiệt độ cỡ một. Không ngụ ý đơn vị vật liệu hay thống kê lượng tử nào. Chuỗi có $N$ nút với chuyển vị $x_{n}(t)$, vận tốc $v_n = \mathrm{d}x_n/\mathrm{d}t$, và khối lượng $m_{n}$. Thế năng của nó là

$$
U = \sum_{n=1}^{N} \left( \frac{1}{2}\kappa_n x_n^2 + \lambda_{\mathrm{D}} x_n^4 \right) + \sum_{n=1}^{N-1} \left[ \frac{k_n}{2} r_n^2 + \frac{\alpha_n}{3} r_n^3 + \frac{\beta_n}{4} r_n^4 \right], \qquad r_n = x_{n+1} - x_n . \qquad (1)
$$

Ở đây $\kappa_{n}$ là ghim điều hòa tại nút tùy chọn, $\lambda_{\mathrm{D}}$ là hệ số bậc bốn tại nút, $k_{n}$ là lò xo điều hòa của liên kết, và $\alpha_{n}$, $\beta_{n}$ là hệ số bậc ba và bậc bốn của liên kết. Trong đường cơ sở BISL, $\kappa_{n} = \alpha_{n} = \beta_{n} = 0$ và $k_{n} = 1$. Khối lượng BISL xen kẽ như $m_{\mathrm{odd}} = m_{1}$ và $m_{\mathrm{even}} = m_{2}$; theo thứ tự mảng bắt đầu từ 0, chỉ số chẵn có khối lượng $m_{1}$ và chỉ số lẻ có khối lượng $m_{2}$. Lựa chọn tôpô là $m_{1} = 0.5, m_{2} = 2.0$; lựa chọn gương tầm thường là $m_{1} = 2.0, m_{2} = 0.5$.

Phương trình chuyển động với các bể Langevin trên hai nút đầu mút là

$$
m_n \ddot{x}_n = -\frac{\partial U}{\partial x_n} - \lambda_n \dot{x}_n + \sqrt{2\lambda_n T_n}\,\xi_n(t), \qquad \left\langle \xi_n(t)\xi_m(t')\right\rangle = \delta_{nm}\delta(t - t'). \qquad (2)
$$

trong đó $\lambda_{n} = \lambda$ tại các nút $1$ và $N$ và bằng 0 ở miền trong, và $T_{1} = T_{\mathrm{L}}$, $T_{N} = T_{\mathrm{R}}$, với $T_{\mathrm{L}}$ và $T_{\mathrm{R}}$ là nhiệt độ của bể trái và bể phải. Nhiệt độ động năng cục bộ là $T_n = m_n \langle v_n^2\rangle$. Quy ước bể này theo tài liệu [1]: lực ma sát xuất hiện dưới dạng $-\lambda_n v_n$ trong phương trình khối lượng, nên ma sát hiệu dụng trên một đơn vị khối lượng là $\lambda_{n}/m_{n}$. Khi khối lượng hai đầu mút khác nhau, điều này có ý nghĩa, và nó khác với số hạng Langevin trên một đơn vị khối lượng không được nhân tỉ lệ. Với tính phi điều hòa bậc bốn tại nút, $\partial U/\partial x_n$ có chứa $4\lambda_{\mathrm{D}} x_n^3$.

### 2.2 Ánh xạ BISL–SSH và bất biến tôpô

Ma trận động lực của BISL điều hòa là $\mathbf{D} = \mathbf{M}^{-1/2}\mathbf{K}\mathbf{M}^{-1/2}$, với các trị riêng $\omega_{j}^{2}$ và các vector riêng có trọng số khối lượng $u_{j}$; chuyển vị vật lý là $\mathbf{x} = \mathbf{M}^{-1/2}\mathbf{u}$. Ma trận biến dạng của $N - 1$ mode khác 0 là [1] (Công thức (3))

$$
\left(\mathbf{H}_{\mathrm{s}}\right)_{nn} = -\left(\frac{1}{m_n} + \frac{1}{m_{n+1}}\right), \qquad \left(\mathbf{H}_{\mathrm{s}}\right)_{n,n-1} = \frac{1}{m_n}, \qquad \left(\mathbf{H}_{\mathrm{s}}\right)_{n,n+1} = \frac{1}{m_{n+1}}. \qquad (3)
$$

Với $t_{1} = 1/m_{2}$, $t_{2} = 1/m_{1}$, ma trận $\mathbf{H}_{\mathrm{SSH}} = \mathbf{H}_{\mathrm{s}} + (t_1 + t_2)\mathbf{I}$ là chuỗi SSH có đường chéo bằng 0 và các tích nhảy xen kẽ $t_{1}, t_{2}, t_{1}, \ldots$. Các trị riêng của nó thỏa mãn

$$
E_j = t_1 + t_2 - \omega_j^2 . \qquad (4)
$$

Hamiltonian Bloch trong ô đơn vị hai nút là $\mathbf{H}(k) = \begin{pmatrix} 0 & q(k) \\ q(k)^{*} & 0 \end{pmatrix}$ với $q(k) = t_1 + t_2 \exp(-\mathrm{i}ka)$, trong đó $a$ là hằng số mạng (được đặt bằng một trong mô hình số). Số vòng là

$$
\nu = \frac{1}{2\pi}\oint_{\mathrm{BZ}} \mathrm{d}\arg q(k). \qquad (5)
$$

Với định hướng dùng trong mã và trong tài liệu [1], $\nu = 1$ khi $t_{2} > t_{1}$ (nghĩa là $m_{1} < m_{2}$) và $\nu = 0$ khi $t_{1} > t_{2}$. Dấu phụ thuộc vào quy ước ô đơn vị; giá trị tuyệt đối phân biệt hai pha. Hamiltonian SSH có đối xứng chiral $\boldsymbol{\Gamma}\mathbf{H}_{\mathrm{SSH}}\boldsymbol{\Gamma}^{-1} = -\mathbf{H}_{\mathrm{SSH}}$ với $\boldsymbol{\Gamma} = \mathrm{diag}(+1, -1, +1, \ldots)$. Với một chuỗi vô hạn hoặc nửa vô hạn ở pha không tầm thường, tồn tại một trạng thái biên năng lượng bằng 0 tại $E = 0$, ánh xạ sang $\omega_{\mathrm{edge}}^{2} = t_{1} + t_{2}$.

Phân loại ở kích thước hữu hạn là điểm then chốt ở đây. $N$ khối lượng tạo ra $N - 1$ nút biến dạng. Với $N = 20$, chuỗi biến dạng có $19$ nút, một số lẻ. Một chuỗi như vậy có một trạng thái năng lượng bằng 0 với mọi $t_{1} \ne t_{2}$; nó nằm bên trái khi $t_{1} < t_{2}$ và bên phải khi $t_{1} > t_{2}$. Hai trật tự khối lượng là ảnh gương của nhau, không phải một chuỗi tôpô đối lập với một chuỗi không có mode biên. Với $N = 21$, chuỗi biến dạng có $20$ nút: pha tôpô có hai trạng thái biên lai hóa gần $E = 0$, còn pha tầm thường không có trạng thái nào. Sự khác biệt này được kiểm chứng ở Mục 4.1 và là lý do vì sao một so sánh sạch ở $N = 20$ tự nó không thể nhận diện đóng góp của tôpô khối.

### 2.3 Đối chứng cộng hưởng biên và chẩn đoán lực phi tuyến

Họ cấu hình đối chứng ở Pha III giữ khối tầm thường ($m_{1} = 2.0, m_{2} = 0.5$, số vòng bằng 0) và sửa hai khối lượng đầu tiên, lò xo đầu tiên, cùng ghim tại nút ở biên để đặt một mode trong vùng cấm tại $\omega^{2} = 2.5$. Biên dạng tắt dần được cố định bởi một tham số $u$:

$$
\mathbf{x} = [u,\, 1,\, -1/4,\, -1/4,\, 1/16,\, 1/16,\, \ldots]. \qquad (6)
$$

Với khối lượng biên cho trước $m_{1}^{\prime}, m_{2}^{\prime}$ và lò xo đầu tiên $k_{1}$, các giá trị ghim bên trái thỏa mãn các phương trình biên tại $\omega^{2} = 2.5$ là

$$
\kappa_1 = 2.5\,m_1^{\prime} - k_1\frac{u - 1}{u}, \qquad \kappa_2 = 2.5\,m_2^{\prime} - 1.25 + k_1(u - 1), \qquad (7)
$$

và một ghim bên phải $\kappa_{\mathrm{R}}$ đẩy mode biên phải của chuỗi tầm thường vào vùng năng lượng trên. Cấu hình đối chứng chính dùng $m_{1}^{\prime} = 0.5$, $m_{2}^{\prime} = 1.219389$, $k_{1} = 0.75$, $u = 2.883806$, $\kappa_{\mathrm{R}} = 1.0$, và các khối lượng còn lại trong khối theo trật tự tầm thường. Nó được chọn để khớp tần số mode tôpô, tỉ số tham gia nghịch đảo (IPR), độ dài định xứ, trọng số tại nút đầu tiên, và trọng số tiếp xúc $C_1 = m_1 X_1^2$ của một mode chuẩn hóa theo khối lượng $\mathbf{X}$.

Khớp một mode không bảo đảm khớp toàn bộ phổ biên. Do đó chúng tôi tính mật độ trạng thái cục bộ (LDOS) tại biên trong ba cửa sổ: âm học ($\omega^{2} \le \omega_{\mathrm{lo}}^{2}$), trong vùng cấm ($\omega_{\mathrm{lo}}^{2} < \omega^{2} < \omega_{\mathrm{hi}}^{2}$), và quang học ($\omega^{2} \ge \omega_{\mathrm{hi}}^{2}$). Chúng tôi cũng ước lượng lực phi tuyến tại biên trong tập hợp cân bằng điều hòa ở $T_{\mathrm{ref}} = 1$. Với một chuyển vị Gauss có phương sai $\sigma_{x}^{2} = \langle x_{i}^{2}\rangle$,

$$
F_{\mathrm{rms},i} = 4\lambda_{\mathrm{D}}\sqrt{\langle x_i^6\rangle} = 4\lambda_{\mathrm{D}}\sqrt{15}\,\sigma_x^3 . \qquad (8)
$$

Hiệp phương sai suy ra từ ma trận độ cứng điều hòa dưới dạng $\langle \mathbf{x}\mathbf{x}^{\mathsf{T}}\rangle = T_{\mathrm{ref}}\mathbf{K}^{+}$, dùng giả nghịch đảo cho mode không tịnh tiến. Chẩn đoán này đo độ mạnh cục bộ của lực bậc bốn tại mỗi tiếp xúc với bể. Nó không phải là phép khớp vào dữ liệu vận chuyển.

### 2.4 Mô hình SSH cơ học và các lớp mất trật tự

Pha V dùng một mô hình khác để kiểm tra vai trò của đối xứng chiral. Đó là một chuỗi SSH cơ học có khối lượng đồng nhất với $N = 19$, khối lượng $m = 1$, các lò xo xen kẽ $t_{1} = 0.5$, $t_{2} = 2.0$, và các ghim tại nút được chọn sao cho mọi phần tử đường chéo của độ cứng đều bằng $c = t_{1} + t_{2} = 2.5$:

$$
\kappa_i = c - \sum_{\text{các liên kết kề}} k_j . \qquad (9)
$$

Với lựa chọn này, $\mathbf{D} = c\mathbf{I} + \tilde{\mathbf{D}}$ và $\tilde{\mathbf{D}}$ chỉ có phần ngoài đường chéo giữa các phân mạng, nên $\boldsymbol{\Gamma}(\mathbf{D} - c\mathbf{I})\boldsymbol{\Gamma}^{-1} = -(\mathbf{D} - c\mathbf{I})$ đúng chính xác. Chuỗi có trật tự có một mode biên tại $\omega^{2} = c = 2.5$.

Ba lớp mất trật tự được so sánh, tất cả đều có cùng chuẩn Frobenius $\lVert \Delta\mathbf{D}\rVert_{\mathrm{F}}$ cho mỗi mẫu thực hiện:

- **STS (bảo toàn chiral):** độ mạnh liên kết bị giảm theo $t_n \to t_n(1 - \sigma u_n)$ với $u_{n} \sim \mathcal{U}(0,1)$, và các ghim được tính lại theo quy tắc đường chéo không đổi. Đối xứng chiral vẫn đúng chính xác.
- **Tại nút (phá vỡ chiral):** các lò xo có trật tự được giữ nguyên và thêm ghim ngẫu nhiên không âm, lấy từ $\lvert\mathcal{N}(0,1)\rvert$ và được nhân tỉ lệ theo chuẩn của nhiễu STS. Tính không âm giữ cho ma trận độ cứng nửa xác định dương.
- **Láng giềng gần thứ hai (NNN, phá vỡ chiral):** thêm các lò xo ngẫu nhiên giữa các láng giềng gần thứ hai với cùng chuẩn Frobenius. Lớp này chỉ dùng cho chẩn đoán điều hòa vì bộ tích phân vận chuyển không có lực NNN.

Vận chuyển ở Pha V dùng cùng số hạng bậc bốn tại nút $\lambda_{\mathrm{D}} = 0.1$ như đường cơ sở BISL. Chi tiết này quan trọng: ma trận động lực tĩnh của chuỗi STS có tính chiral, nhưng thế bậc bốn tại nút trong các phương trình chuyển động không bất biến dưới phép biến đổi chiral. Vì vậy Pha V kiểm tra liệu một phổ tuyến tính có tính chiral có bảo vệ chỉnh lưu phi tuyến hay không khi chính tính phi tuyến phá vỡ đối xứng đó.

### 2.5 Dòng nhiệt, độ dẫn và chỉnh lưu

Dòng qua liên kết ở trạng thái dừng là

$$
J_{n+1/2} = -\frac{1}{2}\left\langle (v_n + v_{n+1}) V'_n(r_n)\right\rangle , \qquad V'_n(r) = k_n r + \alpha_n r^2 + \beta_n r^3 . \qquad (10)
$$

Quy ước dấu được cố định bởi phương trình liên tục: $J$ dương chảy từ trái sang phải. Gọi $J_{\mathrm{F}}$ là dòng trung bình khi bể nóng ở bên trái ($T_{\mathrm{L}} = 1.5, T_{\mathrm{R}} = 0.5$) và $J_{\mathrm{R}}$ là dòng trung bình khi bể nóng ở bên phải ($T_{\mathrm{L}} = 0.5, T_{\mathrm{R}} = 1.5$). Hệ số chỉnh lưu có dấu, độ dẫn trung bình và độ lớn chỉnh lưu là

$$
R_{\mathrm{s}} = \frac{\left|J_{\mathrm{F}}\right| - \left|J_{\mathrm{R}}\right|}{\left|J_{\mathrm{F}}\right| + \left|J_{\mathrm{R}}\right|}, \qquad G_{\mathrm{avg}} = \frac{\left|J_{\mathrm{F}}\right| + \left|J_{\mathrm{R}}\right|}{2\Delta T}, \qquad R = \left|R_{\mathrm{s}}\right|, \qquad \Delta T = 1 . \qquad (11)
$$

Do đó $R_{\mathrm{s}} < 0$ nghĩa là thiên áp nghịch mang độ lớn dòng lớn hơn. Với chuỗi tôpô $N = 20$, mode biên nằm bên trái; vì thế $R_{\mathrm{s}} < 0$ nghĩa là dòng lớn hơn khi bể lạnh ở phía có trạng thái biên. Với chuỗi gương tầm thường, mode biên nằm bên phải và dấu của $R_{\mathrm{s}}$ bị đảo. Chúng tôi luôn báo cáo các dòng có dấu $J_{\mathrm{F}}$ và $J_{\mathrm{R}}$ cùng với $R_{\mathrm{s}}$.

Phép quét $\lambda_{\mathrm{D}}$ dùng mô hình bậc bốn tại nút từ tài liệu [1]. Pha IV thêm tính phi điều hòa trên liên kết. Thế của liên kết là

$$
V_n(r) = \frac{k_n}{2}r^2 + \frac{\alpha_n}{3}r^3 + \frac{\beta_n}{4}r^4 . \qquad (12)
$$

Để so sánh tính phi tuyến tại nút và trên liên kết, chúng tôi khớp lực phi tuyến quân phương trong tập hợp cân bằng điều hòa ở $T_{\mathrm{ref}} = 1$. Với các hệ số liên kết đồng nhất, điều này cho

$$
4\lambda_{\mathrm{D}}\sqrt{\langle x_i^6\rangle_{\mathrm{mean}}} = \beta\sqrt{\langle r_n^6\rangle_{\mathrm{mean}}}. \qquad (13)
$$

Vì hai vế gán trọng số khác nhau cho các nút và các liên kết, không tồn tại cách chuẩn hóa duy nhất. Do đó Pha IV kiểm tra bốn tiêu chí: lực RMS toàn cục, lực RMS cục bộ tại biên, hệ số bậc bốn chiếu lên mode biên, và tổng năng lượng phi điều hòa. Định nghĩa của chúng được trình bày ở Mục 4.4.

***

## 3. Phương pháp số

### 3.1 Tích phân Langevin

Mọi mô phỏng vận chuyển dùng phép tách BAOAB của động lực Langevin [10]. Một bước kích thước $\Delta t$ gồm nửa cú đá (kick), nửa bước trôi (drift), một phép cập nhật vận tốc Ornstein–Uhlenbeck chính xác, một nửa bước trôi nữa, và cú đá nửa bước cuối cùng. Với một nút đầu mút ghép với bể có nhiệt độ $T_{\mathrm{b}}$ và ma sát $\lambda$, phép cập nhật vận tốc là

$$
v \leftarrow c_1 v + c_2 \eta , \qquad c_1 = \exp\left[-\frac{\lambda}{m}\Delta t\right], \qquad c_2 = \sqrt{\frac{T_{\mathrm{b}}}{m}\left(1 - c_1^2\right)}, \qquad (14)
$$

với $\eta$ là biến ngẫu nhiên chuẩn tắc. Sơ đồ BAOAB chính xác bậc hai cho lấy mẫu cấu hình và ổn định với các bước thời gian dùng ở đây. Nhân sản xuất dùng Numba với `fastmath=True`. Các nhân kiểm chứng và kiểm toán chuẩn hóa dùng `fastmath=False` và theo dõi công của bể điều nhiệt một cách chính xác rời rạc. Tần số mode chuẩn lớn nhất thỏa mãn $\Delta t\,\omega_{\mathrm{max}} \approx 0.07$ tại $\Delta t = 0.05$, thấp hơn nhiều so với giới hạn ổn định; các phép kiểm tra hội tụ ở Mục 4.6 đo sai số rời rạc còn lại.

Mỗi quỹ đạo bắt đầu từ chuyển vị bằng 0 và vận tốc rút từ phân bố Gauss ở nhiệt độ trung bình với khối lượng đúng. Giai đoạn cân bằng được loại bỏ. Giai đoạn sản xuất được chia thành các khối; mỗi quỹ đạo báo cáo dòng trung bình qua liên kết và chuỗi giá trị theo khối. Thanh sai số trong bảng cho một dòng điện là sai số chuẩn của các trung bình quỹ đạo độc lập, $\mathrm{SE} = s/\sqrt{n}$, trong đó $s$ là độ lệch chuẩn mẫu của các trung bình quỹ đạo và $n$ là số quỹ đạo, không phải sai số chuẩn giữa các khối bên trong một quỹ đạo. Các chẩn đoán theo khối chỉ được dùng để kiểm tra rằng cửa sổ sản xuất đủ dài và tương quan giữa các khối nhỏ.

### 3.2 Công chính xác của bể điều nhiệt và cân bằng năng lượng

Trong một bước BAOAB, phép cập nhật bể điều nhiệt (O) chỉ làm thay đổi động năng của nút đầu mút. Năng lượng chính xác được bể trái bơm vào trong một lần cập nhật là

$$
\Delta E_{\mathrm{L}} = \frac{m_1}{2}\left[(v_1^{+})^2 - (v_1^{-})^2\right], \qquad (15)
$$

và tương tự cho bể phải. Công suất rời rạc chính xác là $J_{\mathrm{O,L}} = \sum \Delta E_{\mathrm{L}} / t_{\mathrm{prod}}$ và $J_{\mathrm{O,R}} = -\sum \Delta E_{\mathrm{R}} / t_{\mathrm{prod}}$, trong đó $t_{\mathrm{prod}} = N_{\mathrm{steps}} \Delta t$. Chúng tôi định nghĩa sai số dư cân bằng tổng năng lượng là

$$
\mathcal{R} = J_{\mathrm{O,L}} - J_{\mathrm{O,R}} - \frac{E_{\mathrm{end}} - E_{\mathrm{start}}}{t_{\mathrm{prod}}} . \qquad (16)
$$

Sai số dư này so sánh công ròng của bể điều nhiệt với độ thay đổi quan sát được của năng lượng hệ vật lý. Năng lượng trao đổi trong bước bể điều nhiệt $\Delta E$ được ghi lại chính xác, nhưng BAOAB ở bước thời gian hữu hạn không bảo toàn chính xác Hamiltonian vật lý: các bước cú đá và trôi tất định có thể thêm sai lệch năng lượng hữu hạn. Sai lệch đó là một phần của $\mathcal{R}$, nên $\mathcal{R}$ không đồng nhất bằng 0 ngay cả khi công của bể điều nhiệt được ghi chính xác. Chúng tôi báo cáo sai số dư được chuẩn hóa bởi $\lvert J\rvert$; nó giảm theo bước thời gian ở Pha VI. Phép kiểm tra này chính xác hơn đại lượng thay thế cho công suất bể liên tục

$$
J_{\mathrm{bath},i} = \lambda_i\left(\frac{T_i}{m_i} - \langle v_i^2\rangle\right), \qquad (17)
$$

vì hai số hạng trong đại lượng thay thế đều cỡ $\lambda T/m \approx 0.03$, lớn hơn nhiều so với dòng ròng cỡ $2 \times 10^{-3}$. Do đó nhiễu lấy mẫu nhỏ trong $\langle v_i^2\rangle$ gây ra dao động tương đối lớn trong đại lượng thay thế ngay cả khi sai số dư cân bằng rời rạc nhỏ. Pha VI dùng công rời rạc chính xác cho đánh giá hội tụ của nó.

### 3.3 Giao thức và khác biệt bộ tích phân giữa các pha

Các pha dùng những thiết lập số khác nhau. Bảng 1 tóm tắt chúng. Ba khác biệt có ý nghĩa cho việc diễn giải:

1. **Nhân sản xuất so với nhân kiểm chứng.** Pha II–V và các lần chạy dài của Pha VI dùng `fastmath=True` và $\Delta t = 0.05$. Kiểm chứng lại Pha III, kiểm toán chuẩn hóa Pha IV và kiểm chứng bước thời gian Pha VI dùng `fastmath=False` và công rời rạc chính xác. Kiểm chứng lại Pha III dùng $\Delta t = 0.025$ và thời gian vật lý ngắn hơn lần chạy sản xuất gốc của Pha III. Hai giao thức Pha III đồng thuận trong sai số, nhưng chỉ lần kiểm chứng lại có chẩn đoán công chính xác.
2. **Nhân kiểm toán Pha IV.** Kiểm toán chuẩn hóa dùng một nhân bậc bốn liên kết riêng với $\beta$ vô hướng và không có số hạng bậc ba. Nó dùng $\Delta t = 0.025$, thời gian cân bằng $2 \times 10^{5}$, thời gian sản xuất $4 \times 10^{5}$, và 80 khối. Các giá trị $R_{\mathrm{s}}$ tuyệt đối của nó không nên trộn với lần chạy sản xuất Pha IV dài hơn ở $\Delta t = 0.05$.
3. **Mở rộng Pha V.** Tám mẫu thực hiện mất trật tự đầu tiên đến từ lần chạy thử với thời gian cân bằng và sản xuất $5 \times 10^{5}$, 100 khối, và bốn quỹ đạo cho mỗi hướng. Hai mươi bốn mẫu thực hiện mới dùng thời gian cân bằng và sản xuất $2.5 \times 10^{5}$, 50 khối, và hai quỹ đạo cho mỗi hướng. Ước lượng $R_{\mathrm{s}}$ theo từng mẫu thực hiện kết hợp cả hai tập. Điều này làm độ chính xác của Pha V không đồng nhất và là một hạn chế của bộ dữ liệu hiện có.

**Bảng 1.** Giao thức mô phỏng theo pha. Tham số đầy đủ nằm trong [bảng Markdown](tables/table1_protocols.md); giá trị đọc được bằng máy nằm trong [bảng CSV](tables/table1_protocols.csv).

| Pha | Hệ | $N$ | Thế năng | $\Delta t$ | Cân bằng | Sản xuất | Số seed/hướng | Bộ tích phân |
|------|-------------|-----:|-------------|--------------|------------|------------|-------------|---------------|
| I | BISL điều hòa | $20, 21$ | điều hòa | — | — | — | — | chéo hóa chính xác |
| II | BISL nền | $20$ | tại nút, $\lambda_{\mathrm{D}} = 0.1$ | $0.05$ | $2.0 \times 10^{7}$ bước | $120 \times 10^{5}$ bước | $8$ | BAOAB, `fastmath=True` |
| II | Quét BISL | $20$ | tại nút, $\lambda_{\mathrm{D}} = 0$–0.4 | $0.05$ | $1.5 \times 10^{7}$ bước | $80 \times 10^{5}$ bước | $3$ | BAOAB, `fastmath=True` |
| III | BISL ghép cặp | $20$ | tại nút, $\lambda_{\mathrm{D}} = 0.1$ | $0.05$ | $2.0 \times 10^{7}$ bước | $120 \times 10^{5}$ bước | 32 (topo, chính); 16 (đối chứng khác) | BAOAB, `fastmath=True` |
| III-r | Kiểm chứng lại BISL | $20$ | tại nút, $\lambda_{\mathrm{D}} = 0.1$ | $0.025$ | $3.0 \times 10^{5}$ thời gian | $6.0 \times 10^{5}$ thời gian, 120 khối | $32$ | BAOAB, `fastmath=False`, công chính xác |
| IV | BISL phi điều hòa | $20$ | tại nút hoặc liên kết | $0.05$ | $2.0 \times 10^{7}$ bước | $120 \times 10^{5}$ bước | 24 (topo); 16 (chính) | BAOAB, `fastmath=True` |
| IV-a | Kiểm toán chuẩn hóa BISL | $20$ | bậc bốn tại nút hoặc liên kết | $0.025$ | $2.0 \times 10^{5}$ thời gian | $4.0 \times 10^{5}$ thời gian, 80 khối | $16$ | BAOAB, `fastmath=False` |
| V | SSH cơ học | $19$ | tại nút, $\lambda_{\mathrm{D}} = 0.1$ | $0.05$ | $5.0 \times 10^{5}$ (thử); $2.5 \times 10^{5}$ (mới) | như cân bằng | 4 (thử); 2 (mới); 32 mẫu thực hiện | BAOAB, `fastmath=True` |
| VI | BISL hội tụ | $20$ | tại nút, $\lambda_{\mathrm{D}} = 0.1$ | $0.05$ | $2.0 \times 10^{7}$ hoặc $4.0 \times 10^{7}$ bước | $120$ hoặc $240 \times 10^{5}$ bước | $4$ | BAOAB, `fastmath=True` |
| VI-dt | Kiểm chứng bước thời gian BISL | $20$ | tại nút, $\lambda_{\mathrm{D}} = 0.1$ | $0.05$, $0.025$, $0.0125$, $0.00625$ | $3.0 \times 10^{5}$ thời gian | $3.0 \times 10^{5}$ thời gian, 100 khối | $8$ | BAOAB, `fastmath=False`, công chính xác |

### 3.4 Xử lý thống kê

Các thanh sai số của đường cơ sở và giai đoạn sản xuất lan truyền sai số của dòng thuận và dòng nghịch độc lập bằng phương pháp delta. Với hệ số chỉnh lưu ở Công thức (11),

$$
\sigma_{R_{\mathrm{s}}}^2 = \left(\frac{\partial R_{\mathrm{s}}}{\partial \left|J_{\mathrm{F}}\right|}\right)^2\sigma_{\mathrm{F}}^2 + \left(\frac{\partial R_{\mathrm{s}}}{\partial \left|J_{\mathrm{R}}\right|}\right)^2\sigma_{\mathrm{R}}^2, \qquad \frac{\partial R_{\mathrm{s}}}{\partial \left|J_{\mathrm{F}}\right|} = \frac{2\left|J_{\mathrm{R}}\right|}{\left(\left|J_{\mathrm{F}}\right| + \left|J_{\mathrm{R}}\right|\right)^2}, \qquad \frac{\partial R_{\mathrm{s}}}{\partial \left|J_{\mathrm{R}}\right|} = -\frac{2\left|J_{\mathrm{F}}\right|}{\left(\left|J_{\mathrm{F}}\right| + \left|J_{\mathrm{R}}\right|\right)^2}. \qquad (18)
$$

Kiểm chứng lại Pha III dùng bootstrap theo cặp trên các chỉ số seed độc lập với 10.000 lần lấy lại cho $R_{\mathrm{s}}$ và cho $\Delta R = R_{\mathrm{s,topo}} - R_{\mathrm{s,primary}}$. Pha V dùng 5.000 lần bootstrap trên 32 mẫu thực hiện mất trật tự. Đại lượng được lưu với tên `p_less_zero` trong bản tóm tắt Pha V là tỉ lệ các hiệu ghép cặp theo từng mẫu thực hiện nhỏ hơn 0; nó không phải giá trị p và chỉ được báo cáo như một tỉ lệ mô tả.

Phép so sánh gương ở Pha II cần xử lý đặc biệt vì trật tự khối lượng tầm thường là ảnh gương không gian của chuỗi tôpô. Đối xứng gương ánh xạ thiên áp thuận trong chuỗi tôpô sang thiên áp nghịch trong chuỗi tầm thường, và nó đảo dấu của $R_{\mathrm{s}}$. Do đó giả thuyết không cho một hiệu ứng cộng hưởng biên thuần túy là

$$
R_{\mathrm{s,topo}} + R_{\mathrm{s,triv,mirror}} = 0, \qquad (19)
$$

không phải $R_{\mathrm{s,topo}} - R_{\mathrm{s,triv}} = 0$. Chúng tôi báo cáo cả hai đối chiếu và nêu rõ đâu là phép kiểm tra gương. Chúng tôi không thực hiện kiểm định tương đương (TOST) cho giả thuyết không; một khác biệt không có ý nghĩa thống kê không phải là bằng chứng về sự tương đương.

Không có mô phỏng nào được dùng để ước lượng các giá trị $\beta$ của Pha IV. Chúng suy ra từ hiệp phương sai điều hòa ở $T_{\mathrm{ref}} = 1$, dùng giả nghịch đảo của ma trận độ cứng. Bốn tiêu chí là: (i) khớp lực phi tuyến RMS trung bình toàn cục; (ii) khớp lực tại nút/liên kết biên đầu tiên; (iii) khớp hệ số bậc bốn chiếu lên mode trong vùng cấm; và (iv) khớp tổng năng lượng phi điều hòa tại $T_{\mathrm{ref}}$.

***
## 4. Kết quả

### 4.1 Pha I: ánh xạ, số vòng và phân loại trạng thái biên ở kích thước hữu hạn

Ánh xạ trị riêng BISL–SSH đúng đến tốt hơn $10^{-10}$ trong các kiểm thử đơn vị, và tích phân số của số vòng đồng thuận với phân loại giải tích $\nu = 1$ cho $m_{1} = 0.5, m_{2} = 2.0$ và $\nu = 0$ cho $m_{1} = 2.0, m_{2} = 0.5$. Vùng cấm của khối là $\omega^{2} \in (1, 4)$ cho cả hai trật tự khối lượng.

Bảng 2 và Hình 1 tóm tắt các chẩn đoán mode biên. Chuỗi tôpô $N = 20$ có một mode trong vùng cấm tại $\omega^{2} = 2.5$, $\omega = 1.58114$, với $\mathrm{IPR} = 0.7847$, độ dài định xứ $\xi = 1.443$, và $99.61\%$ trọng số của nó nằm trên bốn nút bên trái. Trật tự khối lượng tầm thường có cùng tần số, IPR và độ dài định xứ, nhưng mode nằm bên phải ($99.61\%$ trọng số trên bốn nút bên phải). Với $N = 21$, chuỗi tôpô có hai mode biên lai hóa tại $\omega^{2} = 2.499998$ và $2.500002$ với $\mathrm{IPR} = 0.3923$ và khoảng $49.8\%$ trọng số ở mỗi biên; chuỗi tầm thường không có mode trong vùng cấm.

**Bảng 2.** Chẩn đoán tôpô và mode biên ở Pha I. Chuỗi tầm thường $N = 20$ là ảnh gương của chuỗi tôpô và cũng có một mode trong vùng cấm. Bảng đầy đủ: [Markdown](tables/table2_topology_diagnostics.md).

| Cấu hình | $N$ | $m_{1}, m_{2}$ | $t_{1}, t_{2}$ | $\nu$ | Vùng cấm $\omega^{2}$ | $n_{\mathrm{edge}}$ | Mode biên |
| ------------ | ----: | ------- | ------- | ---: | ------ | ------: | -------------------- |
| N20 topo | $20$ | $0.5, 2.0$ | $0.5, 2.0$ | $1$ | $(1, 4)$ | $1$ | $\omega = 1.58114$, $\mathrm{IPR} = 0.7847$, trái |
| N20 triv | $20$ | $2.0, 0.5$ | $2.0, 0.5$ | $0$ | $(1, 4)$ | $1$ | $\omega = 1.58114$, $\mathrm{IPR} = 0.7847$, phải |
| N21 topo | $21$ | $0.5, 2.0$ | $0.5, 2.0$ | $1$ | $(1, 4)$ | $2$ | $\omega^{2} = 2.499998, 2.500002$, $\mathrm{IPR} = 0.3923$ |
| N21 triv | $21$ | $2.0, 0.5$ | $2.0, 0.5$ | $0$ | $(1, 4)$ | $0$ | không có |

![Hình 1](figures/fig1_model_topology.png)

**Hình 1.** (a) Phổ tán sắc BISL cho $t_{1} = 0.5, t_{2} = 2.0$. Vùng tô bóng là vùng cấm $\omega^{2} \in (1,4)$; ngôi sao đánh dấu mode biên trong vùng cấm tại $\omega = \sqrt{2.5}$. (b) Trọng số không gian của mode $p_{n}$ theo chỉ số nút $n$ cho các mode trong vùng cấm của chuỗi tôpô và chuỗi gương tầm thường $N = 20$. Mode tôpô định xứ ở biên trái; mode của chuỗi gương tầm thường định xứ ở biên phải. (c) Quỹ đạo Bloch $q(k)$ trong mặt phẳng phức. Số vòng khác nhau giữa hai trật tự khối lượng, nhưng chuỗi hữu hạn $N = 20$ có một mode trong vùng cấm trong cả hai trường hợp.

Kết quả kích thước hữu hạn là hạn chế then chốt của so sánh sạch ở $N = 20$. Số vòng và vùng cấm của khối mang tính tôpô, nhưng sự tồn tại của đúng một mode biên ở $N = 20$ thì không. Do đó một khác biệt giữa hai trật tự khối lượng tại $N = 20$ cố định có thể đến từ cách kết thúc biên và phổ tiếp xúc cục bộ, ngay cả khi số vòng của khối khác nhau.

### 4.2 Pha II: chỉnh lưu nền, tính phi điều hòa và giả thuyết không đối xứng gương

Tại điểm nền ($N = 20$, $T_{\mathrm{L}} = 1.5$, $T_{\mathrm{R}} = 0.5$, $\lambda = 0.01$, $\lambda_{\mathrm{D}} = 0.1$, $\Delta t = 0.05$, tám seed cho mỗi hướng), chuỗi tôpô cho $J_{\mathrm{F}} = +2.1315 \times 10^{-3} \pm 2.11 \times 10^{-5}$, $J_{\mathrm{R}} = -2.1817 \times 10^{-3} \pm 2.42 \times 10^{-5}$, và $R_{\mathrm{s}} = -0.0116 \pm 0.0074$. Chuỗi gương tầm thường cho $J_{\mathrm{F}} = +2.2024 \times 10^{-3} \pm 2.78 \times 10^{-5}$, $J_{\mathrm{R}} = -2.1229 \times 10^{-3} \pm 3.02 \times 10^{-5}$, và $R_{\mathrm{s}} = +0.0184 \pm 0.0095$. Đây là các ước lượng điểm nhỏ cỡ 1–2%, và dấu của chúng khớp với kỳ vọng rằng thiên áp nghịch mang dòng lớn hơn khi bể lạnh ở phía có trạng thái biên. Cả hai ước lượng đều tương thích với 0 ở mức xấp xỉ 95%, nên đường cơ sở không xác lập được chỉnh lưu có ý nghĩa thống kê.

**Bảng 3.** Dòng nền Pha II ($\times 10^{-3}$) và đối chiếu gương. Giả thuyết không gương là tổng của hai hệ số có dấu vì đối xứng gương đảo dấu. Hiệu cùng thiên áp không phải phép kiểm tra gương. Bảng đầy đủ: [đường nền](tables/table3_phase2_baseline.md), [đối chiếu gương](tables/table3b_phase2_mirror_contrasts.md).

| Hệ | $J_{\mathrm{F}}$ | $\lvert J_{\mathrm{R}}\rvert$ | $R_{\mathrm{s}}$ | $G_{\mathrm{avg}}$ |
| ---------- | ----------: | ----------: | ------------: | ----------: |
| Tôpô | $2.1315 \pm 0.0211$ | $2.1817 \pm 0.0242$ | $-0.0116 \pm 0.0074$ | $2.1566 \times 10^{-3}$ |
| Gương tầm thường | $2.2024 \pm 0.0278$ | $2.1229 \pm 0.0302$ | $+0.0184 \pm 0.0095$ | $2.1626 \times 10^{-3}$ |

| Đối chiếu | Ước lượng | Sai số chuẩn | Diễn giải |
| ------------------ | ---------: | ---------------: | ------------------------------ |
| Giả thuyết không gương $R_{\mathrm{s,topo}} + R_{\mathrm{s,triv}}$ (không ghép cặp) | $+0.00673$ | $0.01206$ | Tương thích với 0 ($z = 0.56$) |
| Giả thuyết không gương (ghép cặp theo chỉ số seed) | $+0.00684$ | $0.00835$ | Tương thích với 0 ($z = 0.82$) |
| Hiệu có dấu cùng thiên áp $R_{\mathrm{s,topo}} - R_{\mathrm{s,triv}}$ | $-0.03001$ | $0.01206$ | Không phải giả thuyết không gương ($z = -2.49$) |

Hình 2 cho thấy phép quét $\lambda_{\mathrm{D}}$ và so sánh ở đường nền. Trong giới hạn điều hòa $\lambda_{\mathrm{D}} = 0$, $R_{\mathrm{s}} = +0.0010 \pm 0.0131$ cho chuỗi tôpô và $+0.0011 \pm 0.0131$ cho chuỗi gương tầm thường, nhất quán với tính tương hỗ. Độ dẫn trung bình giảm từ khoảng $2.48 \times 10^{-3}$ tại $\lambda_{\mathrm{D}} = 0$ xuống $1.23\text{--}1.25 \times 10^{-3}$ tại $\lambda_{\mathrm{D}} = 0.4$. Với chỉ ba seed cho mỗi điểm, phép quét không xác lập được sự tăng đơn điệu của $R_{\mathrm{s}}$ theo $\lambda_{\mathrm{D}}$; các giá trị phân tán trong khoảng xấp xỉ $\pm 0.05$. Các ước lượng điểm ở đường nền nhất quán về bậc độ lớn với chỉnh lưu vài phần trăm được báo cáo trong tài liệu [1], nhưng sai số của chúng bao gồm 0.

Báo cáo dự án trước đây trích dẫn $\Delta R = -0.0068 \pm 0.012$ cho cấu hình đối chứng gương. Con số đó là giá trị âm của hiệu giữa các độ lớn không dấu, $-(\lvert R_{\mathrm{s,topo}}\rvert - \lvert R_{\mathrm{s,triv}}\rvert)$. Nó có cùng giá trị tuyệt đối với giả thuyết không gương vì $R_{\mathrm{s,triv}} > 0$, nhưng quy ước dấu không được nêu ra và công thức được gọi là hiệu chứ không phải tổng. Hiệu có dấu cùng thiên áp là $-0.0300 \pm 0.0121$, cách 0 khoảng $2.5\sigma$. Nó đo sự đảo dấu khi lấy gương và không được diễn giải như một ưu thế tôpô. Bản thân giả thuyết không gương tương thích với 0, mặc dù tám seed cho độ mạnh hạn chế và không có kiểm định tương đương nào được thực hiện.

![Hình 2](figures/fig2_phase2_baseline.png)

**Hình 2.** Đường nền Pha II và phép quét tính phi điều hòa. (a) $R_{\mathrm{s}}$ có dấu theo $\lambda_{\mathrm{D}}$ cho chuỗi tôpô và chuỗi gương tầm thường ($n = 3$). (b) Độ dẫn trung bình. (c) $R_{\mathrm{s}}$ ở đường nền ($n = 8$) với chú thích giả thuyết không gương. (d) Độ lớn dòng ở đường nền; hai hệ gần như là ảnh gương của nhau.

### 4.3 Pha III: kiểm chứng lại và yếu tố gây nhiễu ở biên

Kiểm chứng lại Pha III dùng $\Delta t = 0.025$, 32 seed độc lập cho mỗi hướng, thời gian cân bằng $3 \times 10^{5}$, và thời gian sản xuất $6 \times 10^{5}$, với `fastmath=False` và công rời rạc chính xác. Chuỗi tôpô cho $R_{\mathrm{s}} = -0.0085 \pm 0.0045$ (KTC bootstrap 95% $[-0.0158, -0.0010]$; sai số dư công chính xác $+0.0128\%$ cho chiều thuận và $-0.0081\%$ cho chiều nghịch). Cấu hình đối chứng chính cho $R_{\mathrm{s}} = +0.1684 \pm 0.0044$ (KTC 95% $[+0.1610, +0.1754]$; sai số dư $+0.00357\%$ và $+0.00246\%$). Hiệu ghép cặp là $\Delta R = -0.1769 \pm 0.0051$ (KTC 95% $[-0.1872, -0.1672]$). Các giá trị này đồng thuận với lần chạy sản xuất gốc ở $\Delta t = 0.05$, vốn cho $R_{\mathrm{s}} = -0.0077 \pm 0.0046$ cho chuỗi tôpô và $+0.1691 \pm 0.0049$ cho cấu hình đối chứng.

**Bảng 4.** Vận chuyển được kiểm chứng lại ở Pha III ($\Delta t = 0.025$, $n = 32$ seed cho mỗi hướng, công rời rạc chính xác). Bảng đầy đủ: [Markdown](tables/table5_phase3_transport.md).

| Hệ | $J_{\mathrm{F}}$ ($\times 10^{-3}$) | $J_{\mathrm{R}}$ ($\times 10^{-3}$) | $R_{\mathrm{s}}$ | KTC bootstrap 95% | $G_{\mathrm{avg}}$ ($\times 10^{-3}$) |
|--------------|------------------:|------------------:|----------------------:|------------------------|--------------------:|
| Tôpô | $+2.1190$ | $-2.1552$ | $-0.0085 \pm 0.0045$ | $[-0.0158, -0.0010]$ | $2.1371$ |
| Đối chứng chính | $+2.4311$ | $-1.7302$ | $+0.1684 \pm 0.0044$ | $[+0.1610, +0.1754]$ | $2.0806$ |

Khác biệt lớn không phải là hiệu ứng của tôpô khối. Bảng 5 và Hình 3 trình bày kiểm toán biên. Cấu hình đối chứng khớp với chuỗi tôpô về tần số mode trong vùng cấm ($\omega = 1.58114$, $\omega^{2} = 2.5$), IPR ($0.7858$ so với $0.7847$), độ dài định xứ ($1.427$ so với $1.443$), trọng số tại nút đầu tiên ($0.8801$ so với $0.8824$), và trọng số tiếp xúc ($C_{1} = 0.750$), tất cả trong phạm vi $1\%$. Nó đạt được điều đó bằng cách thay đổi hai khối lượng đầu tiên, lò xo đầu tiên, và khối lượng đầu mút, cùng với việc thêm ghim mạnh. Khối lượng đầu mút bên phải thay đổi từ $2.0$ thành $0.5$; lò xo đầu tiên thay đổi từ $1.0$ thành $0.75$; và các giá trị ghim là $\kappa_1 = 0.7601$, $\kappa_2 = 3.2113$, và $\kappa_{\mathrm{R}} = 1.0$, so với 0 trong chuỗi tôpô. Do đó cấu hình đối chứng chính có cách kết thúc biên khác và phổ tiếp xúc điều hòa khác.

**Bảng 5.** Khớp mode điều hòa và kiểm toán biên cho các hệ ở Pha III. Lực RMS là lực bậc bốn trong tập hợp điều hòa tại $T_{\mathrm{ref}} = 1$. $\mathrm{L1}$, $\mathrm{R1}$ là các nút trái và phải đầu tiên; $m_{\mathrm{L}}$, $m_{\mathrm{R}}$ là khối lượng đầu mút; $k_1$ là hằng số lò xo của liên kết đầu tiên; $\kappa_1$, $\kappa_2$, và $\kappa_{\mathrm{R}}$ là các giá trị ghim biên. Bảng đầy đủ: [Markdown](tables/table6_phase3_mode_audit.md).

| Đại lượng | Tôpô | Đối chứng chính |
| --- | ---: | ---: |
| $\omega$ / $\omega^{2}$ | $1.58114 / 2.5$ | $1.58114 / 2.5$ |
| $\mathrm{IPR}$ | $0.7847$ | $0.7858$ |
| $\xi$ | $1.443$ | $1.427$ |
| $p_{1}$ | $0.8824$ | $0.8801$ |
| $C_{1}$ | $0.7500$ | $0.7500$ |
| $m_{\mathrm{L}}, m_{\mathrm{R}}$ | $0.5, 2.0$ | $0.5, 0.5$ |
| $k_{1}$ | $1.0$ | $0.75$ |
| $\kappa_{1}$, $\kappa_{2}$ (ghim trái) | $0, 0$ | $0.7601, 3.2113$ |
| $\kappa_{\mathrm{R}}$ (ghim phải) | $0$ | $1.0$ |
| $F_{\mathrm{rms}}$ tại $\mathrm{L1}$, $\mathrm{R1}$ | $23.77, 23.77$ | $0.966, 1.43$ |
| LDOS trái (âm học, vùng cấm, quang học) | $0.236, 0.750, 0.014$ | $0.0067, 0.750, 0.243$ |
| LDOS phải (âm học, vùng cấm, quang học) | $0.944, 0, 0.056$ | $0.071, 0, 0.929$ |

![Hình 3](figures/fig3_phase3_control_audit.png)

**Hình 3.** Kiểm chứng lại Pha III và kiểm toán biên. (a) $R_{\mathrm{s}}$ có dấu với KTC bootstrap 95%. (b) Lực quartic tại nút RMS ở các nút bên trái $\mathrm{L1}\text{--}\mathrm{L4}$ và nút bên phải $\mathrm{R1}$, trên thang logarit. (c) Trọng số LDOS tại biên trong các cửa sổ âm học, vùng cấm và quang học. Cấu hình đối chứng chính khớp một mode trong vùng cấm nhưng không khớp toàn bộ phổ biên hay lực phi tuyến.

Lực phi tuyến tại biên giảm khoảng $25$ lần ở tiếp xúc trái và $17$ lần ở tiếp xúc phải. Trọng số LDOS quang học bên trái tăng từ $1.4\%$ lên $24.3\%$, trong khi trọng số âm học bên phải giảm từ $94.4\%$ xuống $7.1\%$ và trọng số quang học bên phải tăng từ $5.6\%$ lên $92.9\%$. Độ dẫn điều hòa của hai hệ khác nhau khoảng $2.3\%$ ($J_{\mathrm{harm}} = 2.477 \times 10^{-3} \pm 4.9 \times 10^{-5}$ cho chuỗi tôpô so với $2.419 \times 10^{-3} \pm 3.5 \times 10^{-5}$ cho cấu hình đối chứng). Do đó chỉnh lưu $17\%$ của cấu hình đối chứng gắn với một tiếp xúc có lực bậc bốn và trọng số phổ rất khác với tiếp xúc tôpô. Đó không phải bằng chứng rằng một cộng hưởng trong khối tầm thường vượt trội hơn một trạng thái biên tôpô, và $\Delta R$ âm cũng không phải bằng chứng cho một ưu thế tôpô. Kiểm toán Pha IV kiểm tra trực tiếp cách diễn giải này.

### 4.4 Pha IV: sự phụ thuộc vào chuẩn hóa của tính phi điều hòa liên kết

Kiểm toán chuẩn hóa Pha IV so sánh mô hình bậc bốn tại nút với các mô hình bậc bốn trên liên kết dưới bốn tiêu chí khớp tại $T_{\mathrm{ref}} = 1$. Các tiêu chí là: lực phi tuyến RMS toàn cục, lực RMS cục bộ tại biên ở nút/liên kết đầu tiên, hệ số bậc bốn chiếu lên mode biên, và tổng năng lượng phi điều hòa. Các hệ số được khớp khác nhau mạnh giữa các hệ và giữa các tiêu chí. Với chuỗi tôpô, $\beta = 3.115$ (toàn cục), $6.138$ (biên), $0.1645$ (mode biên), và $5.579$ (năng lượng). Với cấu hình đối chứng chính, $\beta = 3.088$ (toàn cục), $0.3985$ (biên), $1.866$ (mode biên), và $5.727$ (năng lượng). Do đó không có một $\beta$ đơn lẻ nào khớp được cả hai hệ dưới mọi tiêu chí, và ngay cả tiêu chí toàn cục và tiêu chí năng lượng cũng khác nhau khoảng hai lần.

**Bảng 6.** Kiểm toán chuẩn hóa Pha IV (16 seed mỗi hướng, $\Delta t = 0.025$). $\beta$ là hệ số bậc bốn của liên kết được khớp; mô hình tại nút có $\lambda_{\mathrm{D}} = 0.1$ và $\beta = 0$. Bảng đầy đủ: [Markdown](tables/table7_phase4_norm_audit.md).

| Mô hình / chuẩn hóa | $\beta_{\mathrm{topo}}$ | $R_{\mathrm{s,topo}}$ | $\beta_{\mathrm{primary}}$ | $R_{\mathrm{s,primary}}$ |
|------------------------|---------------------:|-------------------:|-----------------------:|---------------------:|
| Bậc bốn tại nút | $0$ | $-0.0106 \pm 0.0087$ | $0$ | $+0.1843 \pm 0.0068$ |
| Liên kết, lực RMS toàn cục | $3.115$ | $+0.0179 \pm 0.0069$ | $3.088$ | $-0.0148 \pm 0.0059$ |
| Liên kết, lực RMS biên | $6.138$ | $+0.0086 \pm 0.0075$ | $0.3985$ | $-0.0085 \pm 0.0083$ |
| Liên kết, chiếu mode biên | $0.1645$ | $+0.0205 \pm 0.0055$ | $1.866$ | $-0.0090 \pm 0.0064$ |
| Liên kết, tổng năng lượng | $5.579$ | $+0.0086 \pm 0.0059$ | $5.727$ | $-0.0246 \pm 0.0050$ |

![Hình 4](figures/fig4_phase4_normalization.png)

**Hình 4.** Kiểm toán chuẩn hóa Pha IV. (a) $R_{\mathrm{s}}$ có dấu cho mô hình tại nút và bốn cách chuẩn hóa bậc bốn trên liên kết. (b) Các giá trị $\beta$ được khớp. Chỉnh lưu dương lớn của cấu hình đối chứng biến mất dưới mọi cách chuẩn hóa liên kết, và $\beta$ cần thiết phụ thuộc mạnh vào cả hệ lẫn tiêu chí.

Chỉnh lưu $+0.1843 \pm 0.0068$ của cấu hình đối chứng chính dưới tính phi điều hòa bậc bốn tại nút sụp xuống khoảng từ $-0.0085$ đến $-0.0246$ dưới bốn cách chuẩn hóa liên kết. Chuỗi tôpô thay đổi từ $-0.0106 \pm 0.0087$ thành từ $+0.0086$ đến $+0.0205$. Lần chạy Pha IV gốc, vốn dùng chung một giá trị $\beta = 3.115$ khớp với chuỗi tôpô cho cả hai hệ, cũng cho thấy cấu hình đối chứng chính trở nên âm ($R_{\mathrm{s}} = -0.0140 \pm 0.0052$) trong khi chuỗi tôpô trở nên dương ($+0.00865 \pm 0.00383$). Dấu và độ lớn chính xác của các kết quả nhỏ với tính phi điều hòa liên kết phụ thuộc vào mô hình, nhưng hiệu ứng dương lớn của cấu hình đối chứng không bền vững. Hiệu ứng dương lớn của cấu hình đối chứng xuất hiện trong cấu hình đã sửa biên với tính phi điều hòa bậc bốn tại nút được thử. Nó không tồn tại dưới bốn phương án chuẩn hóa bậc bốn trên liên kết được thử. Các thí nghiệm hiện có không tách riêng được đóng góp nhân quả của ghim bất đối xứng và của thế phi điều hòa. Do đó kết quả Pha IV nhất quán với yếu tố gây nhiễu ở biên của Pha III, nhưng nó không chứng minh nguyên nhân và không xác lập một ưu thế chung của cộng hưởng biên tầm thường.

### 4.5 Pha V: độ bền định xứ không suy ra độ bền chỉnh lưu

Chuỗi SSH cơ học có $N = 19$, khối lượng đồng nhất, $t_{1} = 0.5$, $t_{2} = 2.0$, $c = 2.5$, và các ghim biên giữ cho đường chéo không đổi. Đường cơ sở phi điều hòa có trật tự cho $R_{\mathrm{s}} = -0.0861 \pm 0.0090$, trong khi chuỗi điều hòa có trật tự cho $R_{\mathrm{s}} = +0.0100 \pm 0.0216$, nhất quán với 0. Mode biên có trật tự có $\omega^{2} = 2.5$, $\mathrm{IPR} = 0.8824$, và trọng số tại nút đầu tiên $0.9375$.

**Bảng 7.** Nghiên cứu mất trật tự mở rộng ở Pha V ($N_{\mathrm{real}} = 32$ mẫu thực hiện cho mỗi điều kiện). Cột "trong cửa sổ" là tỉ lệ các mẫu thực hiện có mode biên nằm trong $\lvert\omega^2 - c\rvert < 0.15$; IPR là IPR trung bình của mode biên; $R_{\mathrm{s}}$ là chỉnh lưu trung bình theo từng mẫu thực hiện với KTC bootstrap 95%. Bảng đầy đủ: [mất trật tự](tables/table8_phase5_disorder.md), [đối chiếu ghép cặp](tables/table8b_phase5_paired.md).

| $\sigma$ | Lớp | Trong cửa sổ | $\mathrm{IPR}$ | $R_{\mathrm{s}}$ (KTC 95%) |
|------|----------|------------:|----------------:|--------------------------:|
| $0.1$ | STS | $1.00$ | $0.8835$ | $-0.0845$ $[-0.1011, -0.0689]$ |
| $0.1$ | Tại nút | $0.94$ | $0.8820$ | $-0.0882$ $[-0.1042, -0.0725]$ |
| $0.2$ | STS | $1.00$ | $0.8841$ | $-0.0594$ $[-0.0732, -0.0453]$ |
| $0.2$ | Tại nút | $0.56$ | $0.8810$ | $-0.0867$ $[-0.1023, -0.0721]$ |
| $0.4$ | STS | $1.00$ | $0.8850$ | $-0.0399$ $[-0.0631, -0.0185]$ |
| $0.4$ | Tại nút | $0.22$ | $0.8538$ | $-0.0395$ $[-0.0659, -0.0104]$ |
| $0.6$ | STS | $1.00$ | $0.8656$ | $-0.0125$ $[-0.0355, +0.0109]$ |
| $0.6$ | Tại nút | $0.03$ | $0.6895$ | $-0.0573$ $[-0.0914, -0.0247]$ |

![Hình 5](figures/fig5_phase5_disorder.png)

**Hình 5.** Nghiên cứu mất trật tự ở Pha V ($N_{\mathrm{real}} = 32$). (a) Độ dịch tần số trung bình của mode biên so với giữa vùng cấm. (b) IPR của mode biên; đường nét đứt là giá trị khi có trật tự. (c) Chỉnh lưu có dấu với KTC bootstrap 95%. (d) Hiệu ghép cặp $R_{\mathrm{s,onsite}} - R_{\mathrm{s,STS}}$ với KTC 95%. Định xứ tuyến tính được bảo vệ bởi đối xứng STS; chỉnh lưu phi tuyến thì không.

Lớp STS bảo toàn đối xứng chiral đến độ chính xác số: sai số dư chiral lớn nhất là $8.9 \times 10^{-16}$, giá trị trung bình của $\lvert\Delta\omega^2\rvert$ ở mức $10^{-16}$, và mode biên nằm trong cửa sổ trong cả 32 mẫu thực hiện cho mọi $\sigma$. Tại $\sigma = 0.6$, IPR của STS vẫn là $0.8656 \pm 0.0193$, trong khi lớp tại nút giảm xuống $0.6895 \pm 0.0520$ và chỉ nằm trong cửa sổ ở $1/32$ mẫu thực hiện. Do đó sự bảo vệ về phổ và định xứ được kiểm chứng.

Chỉnh lưu hành xử khác. Tại $\sigma = 0.1$, cả hai lớp đều gần giá trị khi có trật tự. Tại $\sigma = 0.2$, hiệu ghép cặp là $-0.0273 \pm 0.0117$ (KTC 95% $[-0.0503, -0.0058]$), nghĩa là lớp tại nút giữ độ lớn lớn hơn. Tại $\sigma = 0.4$, hiệu ghép cặp biến mất ($+0.0004 \pm 0.0161$, KTC $[-0.0285, +0.0332]$). Tại $\sigma = 0.6$, chỉnh lưu của STS suy giảm xuống $-0.0125 \pm 0.0120$, với khoảng tin cậy bao gồm 0, trong khi lớp tại nút vẫn ở $-0.0573 \pm 0.0175$; hiệu ghép cặp là $-0.0447 \pm 0.0210$ (KTC 95% $[-0.0866, -0.0047]$). Tỉ lệ các hiệu ghép cặp âm là $21/32 = 0.656$ tại $\sigma = 0.6$; đó là một tỉ lệ mô tả, không phải giá trị p.

Mô hình có những giới hạn không cho phép đưa ra kết luận chung về tôpô. Nó là một chuỗi SSH cơ học có khối lượng đồng nhất, không phải BISL. Chỉ có một lớp mất trật tự bảo toàn đối xứng (làm mềm liên kết) được mô phỏng. Lớp NNN chỉ dùng cho chẩn đoán điều hòa. Quan trọng nhất, động lực học vận chuyển dùng thế bậc bốn tại nút, vốn không bất biến dưới phép biến đổi chiral ngay cả khi ma trận động lực có tính chiral. Do đó kết quả là một phát biểu về mô hình này: một phổ tuyến tính có tính chiral không bảo vệ chỉnh lưu phi tuyến khi tính phi tuyến phá vỡ chính đối xứng đó. Nó không phải là phép kiểm tra một Hamiltonian phi tuyến hoàn toàn có tính chiral.

### 4.6 Pha VI: hội tụ theo bước thời gian và cân bằng năng lượng

Kiểm chứng bước thời gian ở Pha VI dùng $\Delta t = 0.05, 0.025, 0.0125, 0.00625$, tám seed cho mỗi hướng, `fastmath=False`, và công OU rời rạc chính xác. Sai số dư công chính xác nhỏ và giảm gần như tuyến tính theo $\Delta t$. Tại $\Delta t = 0.05$, sai số dư tuyệt đối lớn nhất là $0.0501\%$ cho chuỗi tôpô và $0.0164\%$ cho cấu hình đối chứng chính. Nó giảm xuống $0.0109\%$ và $0.00345\%$ tại $\Delta t = 0.025$, $0.00348\%$ và $0.00120\%$ tại $\Delta t = 0.0125$, và $0.000745\%$ và $0.000236\%$ tại $\Delta t = 0.00625$. Đây là phép kiểm tra cân bằng năng lượng đúng; đại lượng thay thế cho công suất bể liên tục nhiễu hơn nhiều vì nó trừ hai số hạng lớn cỡ $\lambda T/m$.

**Bảng 8.** Kiểm chứng bước thời gian ở Pha VI. $R_{\mathrm{s}}$ dùng tám seed cho mỗi hướng. Sai số dư là công OU rời rạc chính xác so với $\lvert J\rvert$. Bảng đầy đủ: [Markdown](tables/table9_phase6_dt.md).

| $\Delta t$ | Hệ | $R_{\mathrm{s}}$ | $\lvert J_{\mathrm{F}}\rvert$ ($\times 10^{-3}$) | $\lvert J_{\mathrm{R}}\rvert$ ($\times 10^{-3}$) | Sai số dư chính xác lớn nhất |
| ----: | --------------- | -----------------: | ---------: | ---------: | ------------- |
| $0.05$ | Tôpô | $-0.0022 \pm 0.0149$ | $2.151$ | $2.160$ | $0.0501\%$ |
| $0.05$ | Đối chứng chính | $+0.1824 \pm 0.0109$ | $2.478$ | $1.713$ | $0.0164\%$ |
| $0.025$ | Tôpô | $-0.0073 \pm 0.0125$ | $2.097$ | $2.128$ | $0.0109\%$ |
| $0.025$ | Đối chứng chính | $+0.1660 \pm 0.0135$ | $2.402$ | $1.718$ | $0.00345\%$ |
| $0.0125$ | Tôpô | $-0.0175 \pm 0.0108$ | $2.072$ | $2.145$ | $0.00348\%$ |
| $0.0125$ | Đối chứng chính | $+0.1766 \pm 0.0145$ | $2.410$ | $1.686$ | $0.00120\%$ |
| $0.00625$ | Tôpô | $-0.0084 \pm 0.0107$ | $2.144$ | $2.181$ | $0.000745\%$ |
| $0.00625$ | Đối chứng chính | $+0.1656 \pm 0.0112$ | $2.398$ | $1.717$ | $0.000236\%$ |

![Hình 6](figures/fig6_phase6_convergence.png)

**Hình 6.** Kiểm chứng bước thời gian ở Pha VI. (a) $R_{\mathrm{s}}$ có dấu theo bước thời gian. (b) Sai số dư cân bằng năng lượng tương đối lớn nhất trên thang log–log. (c) Độ lớn dòng thuận và dòng nghịch. Sai số dư giảm theo bước thời gian, trong khi $R_{\mathrm{s}}$ vẫn nằm trong sai số thống kê.

$R_{\mathrm{s}}$ của chuỗi tôpô tương thích với 0 ở mọi bước thời gian; giá trị của nó tại $\Delta t = 0.0125$ ($-0.0175 \pm 0.0108$) là một dao động $1.6\sigma$, không phải độ trôi. Cấu hình đối chứng chính nằm trong khoảng từ $+0.166$ đến $+0.182$ khi bước thời gian thay đổi tám lần, và thay đổi từ $\Delta t = 0.05$ xuống $0.025$ ($+0.0164$) tương đương khoảng $0.95$ sai số chuẩn tổ hợp. Sai số dư cân bằng năng lượng bằng $0.01\%$ hoặc tốt hơn với $\Delta t \le 0.025$, điều này kiểm chứng bộ tích phân và cách cài đặt bể điều nhiệt cho các đại lượng quan sát này.

Các lần chạy lấy trung bình theo khối riêng ở Pha VI dùng bốn quỹ đạo cho mỗi điều kiện và mỗi hướng với 120 hoặc 240 khối. Tự tương quan bậc 1 của chuỗi giá trị theo khối nhỏ (giá trị trung bình nằm trong khoảng từ khoảng $-0.22$ đến $+0.03$; độ lớn lớn nhất là $-0.223 \pm 0.040$ cho trường hợp nghịch của cấu hình đối chứng chính khi chạy dài, trong khi phần lớn các giá trị khác tương thích với 0), và sai số chuẩn theo khối ổn định khi gộp lại theo hệ số hai, bốn và tám. Biên dạng dòng qua liên kết ở miền trong đồng nhất đến độ lệch chuẩn tương đối khoảng $0.1\%$. Cân bằng bể dùng đại lượng thay thế liên tục khép kín trong nhiễu lấy mẫu lớn hơn nhiều của nó. Một chẩn đoán độ trôi nửa chuỗi, trường hợp nghịch của cấu hình chính trong điều kiện `main`, là $-2.18$ sai số chuẩn; các độ trôi khác trong điều kiện chính nằm trong khoảng từ $-0.54$ đến $+0.70$. Chúng tôi ghi nhận đây là một chẩn đoán ở mức biên chứ không phải thất bại, vì cân bằng công chính xác và nghiên cứu bước thời gian là các phép kiểm tra mạnh hơn. Các lần chạy theo khối ở Pha VI cũng ngắn hơn các lần chạy sản xuất Pha III và dùng `fastmath=True`, nên chúng hỗ trợ giao thức thống kê chứ không thay thế các giá trị vận chuyển đã được kiểm chứng lại.

### 4.7 Trạng thái của các luận điểm chính

Bảng 9 phân tách các kết quả đã kiểm chứng, các diễn giải được dữ liệu hỗ trợ, và các giả thuyết chưa giải quyết. Sự phân tách này là một phần của kết quả: bộ dữ liệu hiện có chứa kiểm chứng số mạnh và một đường cơ sở tái lập được, nhưng nó không chứa một phép kiểm tra nhân quả sạch cho tôpô khối.

**Bảng 9.** Trạng thái bằng chứng cho các luận điểm trọng tâm.

| Trạng thái | Luận điểm | Cơ sở |
| --- | --- | --- |
| Đã kiểm chứng | Các mode biến dạng BISL ánh xạ sang năng lượng SSH $E = t_{1} + t_{2} - \omega^{2}$; số vòng là $1$ cho $m_{1} < m_{2}$ và $0$ cho $m_{1} > m_{2}$ | Suy ra chính xác và kiểm thử đơn vị; Bảng 2 |
| Đã kiểm chứng | Tại $N = 20$, cả hai trật tự khối lượng có một mode trong vùng cấm tại $\omega^{2} = 2.5$, ở hai biên đối diện; tại $N = 21$, chuỗi tôpô có hai và chuỗi tầm thường không có | Dữ liệu trị riêng và Hình 1 |
| Đã kiểm chứng | Tính tương hỗ điều hòa và dòng bằng 0 khi đồng nhiệt độ đúng trong sai số | Bảng 10; các kiểm tra Pha II và Pha VI |
| Đã kiểm chứng | Hệ $N = 20$ ở đường nền cho các ước lượng điểm chỉnh lưu 1–2% với sai số bao gồm 0; giả thuyết không gương tương thích với 0 tại $n = 8$ | Bảng 3; Hình 2 |
| Đã kiểm chứng | Cấu hình đối chứng chính ở Pha III khớp một mode trong vùng cấm nhưng thay đổi khối lượng đầu mút, ghim, LDOS và lực phi tuyến tại biên | Bảng 5; Hình 3 |
| Đã kiểm chứng | Giá trị $\beta$ được khớp ở Pha IV không duy nhất; chỉnh lưu lớn của cấu hình đối chứng chính biến mất dưới cả bốn cách chuẩn hóa liên kết | Bảng 6; Hình 4 |
| Đã kiểm chứng | Trong chuỗi SSH cơ học, mất trật tự STS bảo toàn tần số và độ định xứ của mode biên tuyến tính; mất trật tự tại nút thì không | Bảng 7; Hình 5 |
| Đã kiểm chứng | Cân bằng công OU rời rạc chính xác khép kín đến $\le 0.05\%$ tại $\Delta t = 0.05$ và cải thiện khi $\Delta t$ nhỏ hơn; chỉnh lưu ổn định theo bước thời gian trong sai số | Bảng 8; Hình 6 |
| Diễn giải được dữ liệu hỗ trợ | $\Delta R$ lớn ở Pha III không phải là hiệu ứng của tôpô khối; nó nhất quán với ghim biên và bất đối xứng bậc bốn tại nút, nhưng các đóng góp nhân quả riêng lẻ chưa được tách ra | Kiểm toán Pha III cộng với sự sụp đổ của kết quả dưới chuẩn hóa ở Pha IV |
| Diễn giải được dữ liệu hỗ trợ | Trong mô hình Pha V, sự bảo vệ chiral đối với mode biên tuyến tính không suy ra sự bảo vệ chỉnh lưu phi tuyến | Bảng 7 và Hình 5; giới hạn trong mô hình được thử |
| Chưa giải quyết | Liệu tôpô khối có đóng góp độc lập vào chỉnh lưu trong một cấu hình đối chứng sạch, khớp hoàn toàn hay không | Không có cấu hình đối chứng không ghim nào khớp lực phi tuyến biên và LDOS |
| Chưa giải quyết | Liệu có bất kỳ sự bảo vệ tôpô nào của chỉnh lưu phi tuyến tồn tại với một thế phi tuyến bảo toàn chiral hay không | Pha V dùng thế bậc bốn tại nút, vốn phá vỡ đối xứng chiral trong động lực học |

***

## 5. Thảo luận

Kết quả ở đường nền có thể tái lập: một BISL cổ điển với tính phi điều hòa bậc bốn tại nút cho các ước lượng điểm chỉnh lưu nhỏ 1–2% tại điểm tham chiếu, với dấu như kỳ vọng từ phía mode biên; cả hai ước lượng đều tương thích với 0 ở mức xấp xỉ 95%. Giới hạn điều hòa có tính tương hỗ, và cấu hình đối chứng gương nhất quán với một hiệu ứng cộng hưởng biên thuần túy. Đây là những chuẩn tham chiếu hữu ích, và ánh xạ sang mô hình SSH là chính xác. Vấn đề nằm ở bước suy luận tiếp theo. Vì chuỗi hữu hạn $N = 20$ có một mode trong vùng cấm ở cả hai miền số vòng, một so sánh giữa hai trật tự khối lượng ở kích thước đó không tách được bất biến khối. Nó so sánh hai cách kết thúc biên có phổ khác nhau.

Kết quả Pha III cho thấy sai lầm này có thể lớn đến mức nào. Cấu hình đối chứng được thiết kế để khớp một mode trong vùng cấm duy nhất, và nó làm được điều đó một cách chính xác về tần số, IPR, độ dài định xứ, trọng số tại nút đầu tiên và trọng số tiếp xúc. Nhưng nó cũng thay đổi khối lượng đầu mút bên phải và đưa vào ghim để làm suy giảm lực bậc bốn tại cả hai tiếp xúc. Do đó $R_{\mathrm{s}} = +0.168$ của cấu hình đối chứng không phải là thuộc tính của một khối tầm thường có cùng vật lý biên. Nó là thuộc tính của tiếp xúc đã được thử, bị ghim mạnh và kết thúc bất đối xứng. Kết quả Pha IV thu hẹp lập luận này: khi tương tác bậc bốn tại nút được thay bằng tương tác bậc bốn trên liên kết, với bốn cách chuẩn hóa khác nhau theo từng hệ, hiệu ứng dương lớn của cấu hình đối chứng biến mất dưới mọi cách chuẩn hóa được thử. Một ưu thế tôpô thực sự độc lập với thế tại nút sẽ không được kỳ vọng hành xử theo cách này. Tuy nhiên, các thí nghiệm hiện có không tách riêng được các đóng góp nhân quả của ghim bất đối xứng và của thế phi điều hòa. Hành xử ở Pha IV nhất quán với một hiệu ứng phi điều hòa tại tiếp xúc, nhưng nó không chứng minh rằng ghim là nguyên nhân.

Giả thuyết ban đầu H3 của dự án là đối xứng chiral bảo vệ không chỉ mode biên tuyến tính mà cả chỉnh lưu nhiệt của nó. Dữ liệu Pha V không ủng hộ phát biểu đó trong mô hình được thử. Mất trật tự liên kết bảo toàn chiral giữ mode biên cố định ở giữa vùng cấm và giữ IPR của nó gần như không đổi lên đến $\sigma = 0.6$. Tuy vậy chỉnh lưu giảm đều và trở nên tương thích thống kê với 0 tại $\sigma = 0.6$, trong khi mất trật tự tại nút phá vỡ chiral vẫn giữ chỉnh lưu âm lớn hơn. Kết quả này không mâu thuẫn với tương ứng khối–biên: định lý tuyến tính nói về ma trận động lực, còn chỉnh lưu là một đại lượng quan sát phi tuyến ở trạng thái dừng, phụ thuộc nhiệt độ và độ chiếm dụng phụ thuộc tần số. Bài học quan trọng là một bất biến tôpô tuyến tính không nhất thiết chi phối một hệ số vận chuyển phi tuyến.

Phần việc số là một điểm mạnh của bộ dữ liệu. Công chính xác rời rạc của bể điều nhiệt tránh được nhiễu của đại lượng thay thế cho công suất bể liên tục, và sai số dư giảm từ $0.05\%$ xuống dưới $0.001\%$ khi bước thời gian giảm tám lần. Chỉnh lưu của cấu hình đối chứng chính không trôi theo bước thời gian, và chỉnh lưu của chuỗi tôpô tương thích với 0 ở mọi bước thời gian được thử. Các chẩn đoán lấy trung bình theo khối cho thấy cửa sổ sản xuất đủ cho độ chính xác được trích dẫn, với một chẩn đoán độ trôi nửa chuỗi ở mức biên được nêu ở trên. Các kiểm tra này làm cho các phát hiện phủ định và phát hiện có yếu tố gây nhiễu trở nên đáng tin: hiệu ứng lớn của cấu hình đối chứng không phải là tạo tác của bước thời gian, và sự suy giảm chỉnh lưu ở Pha V không được giải thích bằng sai số tích phân.

Hàm ý thực tiễn mang tính phương pháp luận. Các luận điểm rằng một mode biên tôpô làm tăng chỉnh lưu nhiệt phải kiểm soát phổ biên và lực phi tuyến, chứ không chỉ một tần số mode hay IPR. Điều này đặc biệt quan trọng trong các chuỗi một chiều, nơi cách kết thúc quyết định liệu một trạng thái biên có tồn tại hay không. Một phép kiểm tra có thể bảo vệ được trước phản biện sẽ so sánh hai chuỗi có cùng khối lượng biên, cùng LDOS điều hòa tại cả hai tiếp xúc, và cùng phân bố lực phi tuyến tại biên, trong khi chỉ thay đổi số vòng của khối. Nó cũng sẽ dùng một tính phi điều hòa không tự nó phá vỡ đối xứng đang được cho là có tác dụng bảo vệ. Bộ dữ liệu hiện tại không chứa phép kiểm tra đó. Do đó chúng tôi không đề xuất một chiến dịch mới lớn; chúng tôi nêu điều kiện còn thiếu và để nó như một thí nghiệm tương lai được xác định rõ.

Kết luận này nhất quán với tài liệu rộng hơn về phonon học. Chỉnh lưu nhiệt được biết là nhạy với tính bất đối xứng của tiếp xúc, tính phi tuyến và cấu trúc không gian [7–9]. Phonon học tôpô cung cấp một phân loại chặt chẽ cho các mode tuyến tính [4–6], nhưng hệ quả của phân loại đó đối với vận chuyển không tự động xảy ra. Ánh xạ BISL–SSH [1] chính xác cho ma trận biến dạng điều hòa, và đó là điều làm cho mô hình hấp dẫn. Cùng ánh xạ đó cũng cho thấy vì sao phải cẩn thận khi diễn giải: tôpô nằm trong số vòng của khối, còn chỉnh lưu được quan sát nằm trong một bài toán tiếp xúc hữu hạn với các lực phi tuyến.

Cuối cùng, trạng thái bằng chứng ở Bảng 9 xác định phạm vi của bản thảo. Chúng tôi không khẳng định tôpô khối không liên quan đến chỉnh lưu nhiệt. Chúng tôi khẳng định rằng dữ liệu hiện có chưa xác lập được một đóng góp độc lập, và rằng một cấu hình đối chứng được dùng rộng rãi tạo ra hiệu ứng lớn vì những lý do không liên quan đến bất biến khối. Đây là một kết quả kiểm chứng phủ định có thành phần xây dựng: nó nhận diện các điều kiện mà một thí nghiệm quyết định phải thỏa mãn.

***

## 6. Hạn chế

Các hạn chế dưới đây xác định ranh giới của những luận điểm. Chúng không làm yếu kiểm chứng số; chúng ngăn việc diễn giải quá mức.

1. **Mô hình cổ điển và không thứ nguyên.** Mọi kết quả dành cho các chuỗi dao động tử một chiều cổ điển với $k_{\mathrm{B}} = 1$ và khối lượng, hằng số lò xo, nhiệt độ cỡ một. Không có thống kê lượng tử, không có trường lực đặc trưng cho vật liệu, không có thang nhiệt độ tính bằng kelvin, và không có kiểm chứng thực nghiệm.
2. **Kích thước hữu hạn.** Các phép tính chỉnh lưu dùng $N = 20$ cho BISL và $N = 19$ cho chuỗi SSH cơ học. Tại $N = 20$, cả hai miền số vòng của BISL đều có một mode trong vùng cấm. Chẩn đoán $N = 21$ phân tách hai so với không mode biên, nhưng nó không được dùng cho các lần chạy vận chuyển. Không có ngoại suy sang kích thước nhiệt động.
3. **Câu hỏi nhân quả trọng tâm chưa được giải quyết.** Cấu hình đối chứng Pha III thay đổi khối lượng đầu mút, lò xo đầu tiên và ghim biên. Nó khớp một mode trong vùng cấm nhưng không khớp LDOS biên hay lực phi tuyến. Kiểm toán Pha IV xác nhận rằng chỉnh lưu lớn của cấu hình đối chứng không bền vững dưới tính phi điều hòa liên kết. Một cấu hình đối chứng sạch, không ghim, với khối lượng đầu mút được khớp, LDOS điều hòa được khớp tại cả hai tiếp xúc, và phân bố lực phi tuyến tại biên được khớp, vẫn chưa tồn tại.
4. **Không có chuẩn hóa duy nhất cho tính phi điều hòa liên kết.** Bốn tiêu chí ở Pha IV cho các giá trị $\beta$ khác nhau tới một bậc độ lớn giữa các hệ. Do đó các giá trị $R_{\mathrm{s}}$ nhỏ với tính phi điều hòa liên kết phụ thuộc vào mô hình. Kết luận bền vững là sự biến mất của hiệu ứng dương lớn ở cấu hình đối chứng chính, không phải dấu của phần dư nhỏ.
5. **Pha V là một mô hình khác.** Nó dùng chuỗi SSH cơ học có khối lượng đồng nhất với $N = 19$, không phải BISL. Nó kiểm tra một lớp mất trật tự bảo toàn đối xứng (làm mềm liên kết), còn lớp NNN chỉ mang tính điều hòa. Thế vận chuyển là bậc bốn tại nút, vốn phá vỡ đối xứng chiral trong các phương trình chuyển động. Do đó kết quả liên quan đến mô hình này và tính phi tuyến này, không phải mọi hệ phi tuyến có tính chiral.
6. **Lấy mẫu ở Pha V không đồng nhất.** 32 mẫu thực hiện kết hợp tám mẫu thực hiện thử (bốn quỹ đạo cho mỗi hướng, lần chạy dài hơn) với 24 mẫu thực hiện mới (hai quỹ đạo cho mỗi hướng, lần chạy ngắn hơn). Độ chính xác theo từng mẫu thực hiện không đồng đều, và không có nghiên cứu hội tụ bước thời gian riêng cho chuỗi SSH cơ học. Nhãn `p_less_zero` là tỉ lệ các hiệu ghép cặp âm, không phải giá trị p.
7. **Phạm vi thống kê.** Phép kiểm tra gương ở đường nền có tám seed cho mỗi hướng và không có kiểm định tương đương. Một giả thuyết không gương không có ý nghĩa thống kê không phải là bằng chứng rằng chuỗi tôpô và chuỗi gương tương đương. Kiểm chứng lại Pha III có 32 seed cho mỗi hướng và khoảng bootstrap ghép cặp, nhưng thời gian vật lý ngắn hơn và giao thức $\Delta t = 0.025$ khác với lần chạy sản xuất gốc. Các lần chạy lấy trung bình theo khối ở Pha VI dùng bốn quỹ đạo cho mỗi điều kiện và một chẩn đoán độ trôi nửa chuỗi là $-2.18$ sai số chuẩn.
8. **Khác biệt bộ tích phân giữa các pha.** Các lần chạy sản xuất dùng `fastmath=True` và $\Delta t = 0.05$; kiểm chứng lại Pha III, kiểm toán Pha IV và nghiên cứu bước thời gian Pha VI dùng `fastmath=False` và công chính xác. Kiểm toán Pha IV dùng một nhân liên kết riêng, và Pha V kết hợp hai độ dài sản xuất. Các kiểm tra được báo cáo kiểm chứng cách cài đặt số cho các đại lượng quan sát được thử, nhưng các pha không phải là một giao thức thống nhất duy nhất.
9. **Phạm vi của kết quả phủ định.** Việc không có bằng chứng cho một đóng góp độc lập của tôpô khối không phải là bằng chứng cho sự vắng mặt. Một chiều dài chuỗi, điều kiện biên, thế phi tuyến hoặc lớp mất trật tự khác có thể cho thấy một hiệu ứng tôpô. Bản thảo xác lập những gì dữ liệu hiện tại ủng hộ và không ủng hộ.

***

## 7. Kết luận

Chúng tôi đã hoàn thành một kiểm chứng phê phán đối với bộ dữ liệu phonon tôpô Pha I–VI. Ánh xạ BISL–SSH, số vòng và phân loại trạng thái biên ở kích thước hữu hạn là đúng. Đường nền cho các ước lượng điểm chỉnh lưu nhỏ có thể tái lập là 1–2%, tương thích với 0 ở mức xấp xỉ 95%, và các kiểm tra điều hòa và đồng nhiệt độ đều đạt. Phần lõi số vững chắc: công chính xác rời rạc của bể điều nhiệt khép kín đến $0.05\%$ hoặc tốt hơn, cải thiện theo bước thời gian, và chỉnh lưu được kiểm chứng lại ổn định.

Diễn giải khoa học hẹp hơn giả thuyết ban đầu của dự án. Chuỗi $N = 20$ không thể tách tôpô khối khỏi cách kết thúc biên vì cả hai miền số vòng đều có một mode trong vùng cấm. Giả thuyết không gương ở Pha II tương thích với 0 khi dùng quy ước dấu đúng. Hiệu ứng đối chứng lớn ở Pha III bị nhiễu bởi khối lượng đầu mút, ghim, LDOS biên và lực phi tuyến tại biên; nó cũng biến mất dưới cả bốn cách chuẩn hóa tính phi điều hòa liên kết, và các thí nghiệm hiện có không tách riêng được các đóng góp nhân quả của ghim và dạng phi điều hòa. Trong mô hình SSH cơ học ở Pha V, sự bảo vệ của mất trật tự bảo toàn chiral đối với mode biên tuyến tính không mở rộng sang chỉnh lưu phi tuyến. Các phát hiện này không cho thấy tôpô khối không liên quan. Chúng cho thấy bằng chứng hiện có chưa xác lập được một đóng góp tôpô độc lập, và chúng nhận diện cấu hình đối chứng có biên được khớp cần thiết cho một phép kiểm tra quyết định.

Không có mô phỏng mới nào được đề xuất là cần thiết cho các luận điểm nêu ở đây. Bản thảo là một nghiên cứu kiểm chứng và xác định phạm vi: nó giữ lại đường cơ sở có thể tái lập, sửa cách diễn giải thống kê và cách diễn giải cấu hình đối chứng, và xác định các điều kiện tối thiểu cho một phép kiểm tra nhân quả trong tương lai.

***

## Tài trợ

Nghiên cứu này không nhận tài trợ bên ngoài.

## Tuyên bố xung đột lợi ích

Tác giả tuyên bố không có xung đột lợi ích.

## Tuyên bố đóng góp tác giả theo CRediT

Nguyen Dinh Trong Khang: Hình thành ý tưởng, phương pháp luận, phần mềm, kiểm chứng, phân tích hình thức, điều tra, quản lý dữ liệu, trực quan hóa, quản trị dự án, viết – bản thảo gốc, và viết – xem xét & chỉnh sửa. Tác giả chịu trách nhiệm cho mọi khía cạnh của nghiên cứu.

## Khả năng tiếp cận dữ liệu và mã

Các script và dữ liệu gốc được lưu trong kho mã. Mốc Git trước bản thảo này là commit `bc7435a` (`checkpoint: validated Phases I-VI state before manuscript`). Các tài nguyên của bản thảo được tạo từ các đầu ra đã xử lý được lưu bởi `experiments/06_validation/build_manuscript_assets.py`, script này không chạy mô phỏng và chỉ ghi dưới `manuscript/`.

Các đầu vào chính là `data/processed/phase1_summary.json`, `phase2_baseline_summary.json`, `phase2_lambdaD_sweep.json`, `phase3_revalidation.json`, `phase4_norm_audit.json`, `phase5_disorder_expanded.json`, và `phase6_dt_validation.json`. Dữ liệu thô theo từng quỹ đạo nằm trong `data/raw/`. Các bảng đầy đủ đọc được bằng máy nằm trong `manuscript/tables/`. Hướng dẫn tái lập nằm trong [reproducibility.md](reproducibility.md).

***

## Phụ lục A. Các kiểm tra xác thực bổ sung

Bảng 10 tập hợp các kiểm tra về tính tương hỗ điều hòa, đồng nhiệt độ và đáp ứng tuyến tính từ các đầu ra hiện có. Các mục điều hòa có $\lvert R_{\mathrm{s}}\rvert/\mathrm{SE} \le 1.48$ trên bảy điều kiện. Dòng khi đồng nhiệt độ là $1.21 \times 10^{-5} \pm 5.09 \times 10^{-5}$. Lần chạy lại đáp ứng tuyến tính với mười seed ở $\Delta T = 0.4$ cho $R_{\mathrm{s}} = -0.0066 \pm 0.0317$, nhất quán với giới hạn kỳ vọng $R_{\mathrm{s}} \to 0$. Giá trị $\Delta T = 0.4$ với bốn seed trước đó ($-0.096 \pm 0.035$) là một dao động và bị thay thế bởi lần chạy lại với mười seed được lưu trong `phase2_validation.json`.

**Bảng 10.** Các kiểm tra xác thực từ Pha II–V. Bảng đầy đủ: [Markdown](tables/table10_validation_checks.md).

| Kiểm tra | Hệ | Điều kiện | $n$ | Giá trị | $\mathrm{SE}$ |
|---|---|---|---:|---:|---:|
| Tương hỗ điều hòa | tôpô | Quét Pha II, $\lambda_{\mathrm{D}} = 0$ | $3$ | $+0.00101$ | $0.01305$ |
| Tương hỗ điều hòa | gương tầm thường | Quét Pha II, $\lambda_{\mathrm{D}} = 0$ | $3$ | $+0.00106$ | $0.01308$ |
| Tương hỗ điều hòa | tôpô | Pha III, $\lambda_{\mathrm{D}} = 0$ | $8$ | $-0.01366$ | $0.00922$ |
| Tương hỗ điều hòa | đối chứng chính | Pha III, $\lambda_{\mathrm{D}} = 0$ | $8$ | $+0.00278$ | $0.00898$ |
| Tương hỗ điều hòa | tôpô | Pha IV, điều hòa | $24$ | $-0.00149$ | $0.00548$ |
| Tương hỗ điều hòa | đối chứng chính | Pha IV, điều hòa | $16$ | $-0.00013$ | $0.00594$ |
| Tương hỗ điều hòa | SSH cơ học | Pha V, có trật tự, điều hòa | $8$ | $+0.01001$ | $0.02156$ |
| Đồng nhiệt độ | tôpô | $T_{\mathrm{L}} = T_{\mathrm{R}} = 1$, $\lambda_{\mathrm{D}} = 0.1$ | $3$ | $J = 1.21 \times 10^{-5}$ | $5.09 \times 10^{-5}$ |
| Đáp ứng tuyến tính | tôpô | $\Delta T = 0.4$, chạy lại 10 seed | $10$ | $-0.0066$ | $0.0317$ |

***

## Tài liệu tham khảo

1. A. Alseiari and M. Hilke, “Thermal rectification with topological edge states,” arXiv:2312.12374 [cond-mat.mes-hall] (2023). DOI: [10.48550/arXiv.2312.12374](https://doi.org/10.48550/arXiv.2312.12374).
2. W. P. Su, J. R. Schrieffer, and A. J. Heeger, “Solitons in polyacetylene,” Physical Review Letters **42**, 1698–1701 (1979). DOI: [10.1103/PhysRevLett.42.1698](https://doi.org/10.1103/PhysRevLett.42.1698).
3. W. P. Su, J. R. Schrieffer, and A. J. Heeger, “Soliton excitations in polyacetylene,” Physical Review B **22**, 2099–2111 (1980). DOI: [10.1103/PhysRevB.22.2099](https://doi.org/10.1103/PhysRevB.22.2099).
4. J. K. Asbóth, L. Oroszlány, and A. Pályi, *A Short Course on Topological Insulators: Band Structure and Edge States in One and Two Dimensions*, Lecture Notes in Physics **919** (Springer, Cham, 2016). DOI: [10.1007/978-3-319-25607-8](https://doi.org/10.1007/978-3-319-25607-8).
5. M. Z. Hasan and C. L. Kane, “Colloquium: Topological insulators,” Reviews of Modern Physics **82**, 3045–3067 (2010). DOI: [10.1103/RevModPhys.82.3045](https://doi.org/10.1103/RevModPhys.82.3045).
6. Y. Liu, X. Chen, and Y. Xu, “Topological Phononics: From Fundamental Models to Real Materials,” Advanced Functional Materials **30**, 1904784 (2020). DOI: [10.1002/adfm.201904784](https://doi.org/10.1002/adfm.201904784).
7. N. Li, J. Ren, L. Wang, G. Zhang, P. Hänggi, and B. Li, “Colloquium: Phononics: Manipulating heat flow with electronic analogs and beyond,” Reviews of Modern Physics **84**, 1045–1066 (2012). DOI: [10.1103/RevModPhys.84.1045](https://doi.org/10.1103/RevModPhys.84.1045).
8. R. Rurali, “A one-way street for phonon transport: past, present and future of solid-state thermal rectification,” Nano Express **5**, 011001 (2024). DOI: [10.1088/2632-959X/ad2a17](https://doi.org/10.1088/2632-959X/ad2a17).
9. S. Lepri, R. Livi, and A. Politi, “Thermal conduction in classical low-dimensional lattices,” Physics Reports **377**, 1–80 (2003). DOI: [10.1016/S0370-1573(02)00558-6](https://doi.org/10.1016/S0370-1573(02)00558-6).
10. B. Leimkuhler and C. Matthews, “Robust and efficient configurational molecular sampling via Langevin dynamics,” The Journal of Chemical Physics **138**, 174102 (2013). DOI: [10.1063/1.4802990](https://doi.org/10.1063/1.4802990).
11. M. Terraneo, M. Peyrard, and G. Casati, “Controlling the energy flow in nonlinear lattices: a model for a thermal rectifier,” Physical Review Letters **88**, 094302 (2002). DOI: [10.1103/PhysRevLett.88.094302](https://doi.org/10.1103/PhysRevLett.88.094302).
12. B. Li, L. Wang, and G. Casati, “Thermal Diode: Rectification of Heat Flux,” Physical Review Letters **93**, 184301 (2004). DOI: [10.1103/PhysRevLett.93.184301](https://doi.org/10.1103/PhysRevLett.93.184301).
