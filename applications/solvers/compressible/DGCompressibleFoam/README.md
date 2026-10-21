# Đọc và sửa phương trình trong DGCompressibleFoam (CPU)

Tài liệu này dành cho người muốn hiểu solver và thay đổi phương trình mà chưa
biết các lớp lưới, lưu trữ trường, tích phân DG hay trao đổi MPI bên dưới.
Điểm bắt đầu là [DGCompressibleFoam.C](DGCompressibleFoam.C); phần toán nằm trong
[solveAuxiliaryEqn.H](solveAuxiliaryEqn.H) và [stateResiduals](stateResiduals).

Solver dùng phương pháp Discontinuous Galerkin (DG) để rời rạc không gian cho
hệ Navier–Stokes–Fourier (NSF), và time scheme tường minh, ví dụ Runge–Kutta
(RK), để tiến thời gian. Một `stage` là một bước con của time scheme.

## 1. Solver đang giải gì?

Các ẩn được tích phân theo thời gian là

$$
Q=(\rho,\rho\mathbf U,E),\qquad
E=\rho\left(e+\tfrac12|\mathbf U|^2\right).
$$

`E` là tổng năng lượng trên một đơn vị thể tích. Các trường `U`, `T`, `p` được
khôi phục từ các ẩn này và mô hình nhiệt động; chúng không có phương trình RK
độc lập trong solver NSF hiện tại.

Quy ước chung trong code là

$$
\partial_t Q+\nabla\cdot(F_c+F_d)=S.
$$

Khi tắt self-diffusion và bỏ qua các mô hình ổn định bổ sung:

| Phương trình | Thông lượng đối lưu $F_c$ | Thông lượng khuếch tán $F_d$ | Nguồn $S$ |
| --- | --- | --- | --- |
| Khối lượng | $\rho\mathbf U$ | $0$ | $0$ |
| Động lượng | $\rho\mathbf U\otimes\mathbf U+pI$ | $-\tau$ | $\rho\mathbf g$ |
| Tổng năng lượng | $(E+p)\mathbf U$ | $-\tau\cdot\mathbf U-\kappa\nabla T$ | $\rho\mathbf U\cdot\mathbf g$ |

Ở đây

$$
\tau=\mu\left(\nabla\mathbf U+(\nabla\mathbf U)^T
-\tfrac23\operatorname{tr}(\nabla\mathbf U)I\right).
$$

Thông lượng khuếch tán được đặt ở **vế trái**. Ví dụ phương trình có
$+\nabla\cdot(D\nabla q)$ ở vế phải phải dùng `Fd = -D*gradQ` trong code.

### Nhánh self-diffusion

Khi `thermo->selfDiffusion()` bật, solver tính một lần trong mỗi cell:

$$
\mathbf m_D=-c_D\mu\left(\frac{\nabla p}{p}
-\frac12\frac{\nabla T}{T}\right),
\qquad
\tau_D=\mathbf m_D\otimes\mathbf U+\mathbf U\otimes\mathbf m_D
-\tfrac23(\mathbf m_D\cdot\mathbf U)I.
$$

Ba thông lượng khuếch tán trở thành

$$
F_{d,\rho}=\mathbf m_D,\qquad
F_{d,\rho U}=-\tau+\tau_D,\qquad
F_{d,E}=F_{d,\rho U}\cdot\mathbf U-\kappa\nabla T+e\mathbf m_D.
$$

`e` trong thông lượng này lấy từ energy model. Nhánh hiện tại bỏ toàn bộ hạng
$E_k\nabla\cdot\mathbf m_D$, với $E_k=|\mathbf U|^2/2$: không có cả thông
lượng `-Ek*mD` lẫn nguồn `-mD·grad(Ek)`. Khi sửa mô hình, đọc comment trong
[phương trình năng lượng](stateResiduals/assembleEnergyEqnResiduals.H) để giữ
nhất quán lựa chọn này.

Các mô hình artificial/physical diffusion có thể bổ sung thông lượng hoặc hệ
số vận chuyển hiệu dụng. Phần tự khuếch tán `mD` vẫn dùng độ nhớt phân tử.

## 2. Các tên trường cần biết

| Nhóm | Tên trong code | Vai trò |
| --- | --- | --- |
| Bảo toàn | `rho`, `rhoU`, `E` | Các ẩn có hệ số DG, được cập nhật theo thời gian |
| Nguyên thủy | `U`, `T`, `p` | Giá trị khôi phục để tính thông lượng và điều kiện biên |
| Gradient bảo toàn | `SRho`, `SRhoU`, `SE` | Kết quả giải phương trình phụ; không được tiến thời gian |
| Gradient nguyên thủy | `gradU`, `gradT`, `gradP` | Khôi phục từ gradient bảo toàn và quan hệ nhiệt động |
| Nhiệt vật lý | Ví dụ `mu`, `kappa`, `a` | Thermo cung cấp độ nhớt, dẫn nhiệt, vận tốc âm thanh, ... |

`stateFields` gom các nhóm trên. Ví dụ
`stateFields.conservative.rho()` lấy trường mật độ toàn lưới;
`.gaussFields()[cellI]` lấy các giá trị của trường đó trong một cell.
`accessGaussFields.H` đặt các tên ngắn như `rhoG`, `UG`, `pG`, `gradTG`
để công thức phương trình dễ đọc.

### DoF và giá trị Gauss khác nhau thế nào?

Trong một cell, nghiệm DG được biểu diễn bởi

$$
Q_h(\mathbf x)=\sum_j Q_j\phi_j(\mathbf x).
$$

`DoF` (degree of freedom, bậc tự do) là các hệ số $Q_j$. Giá trị Gauss là
giá trị của đa thức tại các điểm
tích phân trong cell và trên mặt. RK sửa DoF; thông lượng đọc giá trị Gauss.
Sau khi sửa DoF phải nội suy lại trước khi dùng thông lượng hoặc detector
phụ thuộc giá trị Gauss.

Một `GaussField` cho cell chứa cả `cellField()` và `faceField()`. Trên mặt:

| Trạng thái | Ý nghĩa |
| --- | --- |
| `minus` | Giá trị từ phía trong cell đang xét |
| `plus` | Giá trị phía cell bên cạnh, hoặc ghost state tại biên vật lý |
| `mid` | Trạng thái tại biên vật lý do mô hình điều kiện biên cung cấp |

Người định nghĩa phương trình cung cấp biểu thức thông lượng; lớp term xử lý
pháp tuyến, tích phân mặt và numerical flux. Không cần tự lặp qua từng mặt.

Các trường trung bình dùng cho output/function objects là biểu diễn phục vụ
hậu xử lý. Chúng không thay thế toàn bộ tập hệ số của nghiệm DG bậc cao.

## 3. Đọc chương trình chính

Sau khi đọc case, tạo lưới, trường và thermo, chương trình tạo bốn đối tượng:

| Đối tượng | Cách hiểu khi sử dụng solver |
| --- | --- |
| `system` | Tập hợp trạng thái, mô hình và các bộ quản lý đang dùng |
| `equations` | Định nghĩa phương trình phụ và residual của bài toán này |
| `stage` | Chuẩn bị và cập nhật một bước con RK theo đúng thứ tự |
| `control` | Điều khiển thời gian, hội tụ, ghi kết quả và báo cáo |

Vòng giải chính có cấu trúc:

```cpp
while (control.loop())
{
    while (control.nextStage())
    {
        stage.prepare(equations);
        equations.updateGradients();
        equations.assembleResiduals();
        if (control.updateResiduals()) break;
        stage.advance(equations);
    }
    control.finishStep(stage, equations);
}
control.finalize();
```

Một vòng ngoài tương ứng một lần tăng thời gian hoặc một vòng pseudo-time
khi dùng local time stepping. Vòng trong chạy các stage của time scheme được
chọn trong case.

| Lệnh | Điều cần hiểu ở mức phương trình |
| --- | --- |
| `stage.prepare` | Đồng bộ trường, xóa residual của stage, cập nhật biên |
| `updateGradients` | Giải gradient bảo toàn, khôi phục gradient nguyên thủy |
| `assembleResiduals` | Tính đóng góp đối lưu, khuếch tán và nguồn vào từng phương trình |
| `updateResiduals` | Kiểm tra tiêu chí hội tụ nếu được cấu hình |
| `stage.advance` | Áp dụng time scheme, limiter và khôi phục thermo |
| `finishStep` | Chuẩn bị output, xử lý hội tụ, chọn bước thời gian tiếp và ghi dữ liệu |

Phần điều phối dùng chung nằm trong
[src/DGCore/compressible/solver](../../../../src/DGCore/compressible/solver/README.md).
Để sửa phương trình thông thường, chỉ cần đọc các file trong solver ứng dụng.
[dgCompressibleEquations.C](solver/dgCompressibleEquations.C) nối các lời gọi
`updateGradients()` và `assembleResiduals()` tới hai khối phương trình hiện có.

## 4. Bước giải biến phụ nằm ở đâu?

[solveAuxiliaryEqn.H](solveAuxiliaryEqn.H) thực hiện hai công việc.

**Thứ nhất**, giải phép chiếu DG cho
`SRho = grad(rho)`, `SRhoU = grad(rhoU)`, `SE = grad(E)`:

$$
M S=-\int_K Q\nabla\phi\,dV
+\int_{\partial K}\phi Q^*\mathbf n\,dS.
$$

`M` là ma trận khối lượng trong cell. Trên mặt nội bộ/processor, `Q*` là trung
bình hai phía; tại biên vật lý dùng `mid` đã được cập nhật bởi mô hình biên.
Hạ tầng lo phép tích phân và áp dụng nghịch đảo ma trận khối lượng.

**Thứ hai**, khôi phục gradient nguyên thủy, ví dụ

$$
\nabla\mathbf U=
\frac{S_{\rho U}-\mathbf U\otimes S_\rho}{\rho}.
$$

Thermo tiếp tục dùng quan hệ năng lượng và EOS để tính `gradT`, `gradP`.
Do đó sửa thông lượng nhớt thường cần sửa công thức trong residual; thêm một
biến cần gradient mới còn phải bổ sung quan hệ khôi phục gradient tương ứng.

## 5. Từ công thức thông lượng tới residual

[assembleStageResiduals.H](stateResiduals/assembleStageResiduals.H) lặp qua
cell, lấy các trường Gauss rồi gọi ba file:

| File | Nội dung toán học |
| --- | --- |
| [assembleMassEqnResiduals.H](stateResiduals/assembleMassEqnResiduals.H) | Bảo toàn khối lượng |
| [assembleMomentumEqnResiduals.H](stateResiduals/assembleMomentumEqnResiduals.H) | Động lượng, ứng suất và trọng lực |
| [assembleEnergyEqnResiduals.H](stateResiduals/assembleEnergyEqnResiduals.H) | Năng lượng, công cơ học, dẫn nhiệt và nguồn |

Ví dụ lấy từ phương trình năng lượng:

```cpp
const auto EFluxExpr =
    (dg::expr(EG) + dg::expr(pG))*dg::expr(UG);

tmp<GaussField<vector>> tEFlux =
    dg::evaluate<vector>(EFluxExpr, cellI, &dgMesh);
```

`dg::expr` cho phép viết công thức theo trường, còn `dg::evaluate` tính giá trị
tại các điểm Gauss. Các phép toán áp dụng cho cả phần trong cell và phần mặt
của trường.

| Cú pháp | Ý nghĩa |
| --- | --- |
| `+`, `-`, `/` | Đại số tại từng điểm Gauss |
| `scalar * vector` | Nhân vô hướng với vector |
| `vector * vector` | Tích dyadic, tạo tensor trong thông lượng động lượng |
| `&` | Tích vô hướng hoặc co tensor tùy kiểu dữ liệu |
| `dg::T`, `dg::tr` | Chuyển vị, trace của tensor |
| `dg::uniform(...)` | Đưa một giá trị hằng vào biểu thức trường |

Biểu thức được đưa vào `dgConvectiveTerm` hoặc `dgDiffusiveTerm`; `updateFlux()`
tính numerical flux trên mặt. `dgSourceTerm` biểu diễn nguồn thể tích.
Cuối cùng code gom các term:

```cpp
dgResidual<scalar, vector> ERes(basisField);
ERes.addTerm(EConvTerm);
ERes.addTerm(EDiffTerm);
// Thêm các term nguồn/ổn định trước calcResidual().
ERes.calcResidual();
timeDisc.addResidual("E", cellI, ERes.R());
```

Đây là minh họa luồng API; file thực tế còn thêm nguồn trọng lực và diffusion
được cấu hình. `scalar, vector` có nghĩa ẩn vô hướng và thông lượng vector;
phương trình động lượng dùng ẩn vector và thông lượng tensor.

Residual tuân theo

$$
M\frac{dQ}{dt}=R,\qquad
R_i=\int_K F\cdot\nabla\phi_i\,dV
-\int_{\partial K}\phi_i\widehat F\cdot\mathbf n\,dS
+\int_K\phi_i S\,dV.
$$

`addResidual` chuyển residual sang bộ tích phân thời gian; nó chưa cập nhật
nghiệm. Không tự nhân thêm `deltaT` hoặc tự áp dụng `M^-1` trong file phương
trình: bộ tích phân thực hiện phần đó khi `stage.advance()` được gọi.

Tên term cũng liên kết với cấu hình flux. Ví dụ `"energyConvTerm"` tra mục
`energyConvTermFlux` trong `fluxSchemes`; đổi tên term cần xem lại cấu hình case.

## 6. Thứ tự cập nhật sau mỗi stage

`stage.advance()` thực hiện:

1. Cập nhật DoF trên **toàn bộ cell**.
2. Nội suy lại giá trị Gauss và lưu trạng thái RK trước limiter trên toàn miền.
3. Áp dụng limiter, đồng bộ trạng thái bảo toàn.
4. Khôi phục trường nguyên thủy/nhiệt động và đồng bộ dữ liệu thermo.

Hai lượt toàn miền đầu tiên bảo đảm nội suy mặt không đọc DoF neighbour của
stage cũ. Khi bổ sung phương trình, giữ nguyên trình tự này. Nếu có biến nguyên
thủy mới, phải khôi phục nó từ trạng thái bảo toàn sau cập nhật/limiter và khi
biên thay đổi; chỉ đăng ký tên trường không tự tạo quan hệ vật lý.

## 7. Bước thời gian, hội tụ và dữ liệu case

Khi bật `adjustTimeStep` hoặc local time stepping, ước lượng đối lưu dùng

$$
\Delta t_K=\frac{\mathrm{maxCo}\,h_K}
{(p+1)^2\max_{\text{Gauss trong cell}}(a+|\mathbf U|)}.
$$

Solver còn giới hạn theo `maxDeltaT` và các mô hình diffusion được hỗ trợ.
Local time stepping dùng bước pseudo-time theo cell; không diễn giải nó như
nghiệm quá độ với một bước thời gian vật lý chung. Khi thêm cơ chế khuếch tán
mới, phải xét cả giới hạn ổn định thời gian của cơ chế đó.

Residual monitor phục vụ tiêu chí dừng hội tụ. Mặc dù lời gọi xuất hiện ở mỗi
stage, mẫu theo dõi được lấy ở stage đầu của vòng ngoài. Residual chuẩn hóa
theo các mẫu đầu; đây không phải sai số nghiệm so với nghiệm chính xác.
Chi tiết cấu hình nằm tại
[dgResidualMonitor/README.md](../../../../src/DGMethod/dgTimeDiscretization/dgResidualMonitor/README.md).

| Dữ liệu case | Nội dung liên quan |
| --- | --- |
| `system/controlDict` | Thời gian, `deltaT`, `adjustTimeStep`, `maxCo`, `maxDeltaT`, output/function objects |
| `system/dgSchemes` | Bậc đa thức, time scheme, local time stepping, `fluxSchemes` |
| `constant/thermophysicalProperties` | Thermo, transport và lựa chọn mô hình nhiệt vật lý |
| `constant/boundaryConditions` | Mô hình biên nén được, trạng thái ghost và trạng thái mặt |
| `constant/dgOptions` | Cấu hình limiter |
| `system/dgSolution` | Điều khiển hội tụ khi được cấu hình |
| Thư mục thời gian bắt đầu | Hệ số DG ban đầu, như `rho_dof0`, `rhoU_dof0`, `E_dof0` và các mode cao hơn |

Trường DG đọc/ghi theo các file `<tên>_dofN`; xem
[tài liệu dgField](../../../../src/DGCoreFields/fields/dgField/README.md).
Khởi tạo từ một case DG hợp lệ giúp giữ đúng số mode, kiểu trường và metadata.

## 8. Muốn sửa gì thì mở file nào?

| Mục tiêu | Điểm sửa chính |
| --- | --- |
| Đổi thông lượng/nguồn của một phương trình NSF | File tương ứng trong `stateResiduals/` |
| Đổi cách xây dựng gradient phục vụ phương trình | `solveAuxiliaryEqn.H` và các quan hệ gradient liên quan |
| Thêm ẩn/phương trình bảo toàn | Xem [hướng dẫn scalar CPU](../DGCompressibleScalarTransportFoam/README.md) |
| Đổi mô hình nhiệt động hoặc điều kiện biên | Mô hình tương ứng trong `src`, cùng cấu hình case |
| Đổi điều phối dùng chung giữa nhiều solver | [DGCore solver](../../../../src/DGCore/compressible/solver/README.md) |
| Đọc bản GPU | [gDGCompressibleFoam](../gDGCompressibleFoam/README.md) |

Các file `advanceStage.H`, `updateBC.H` vẫn tồn tại để phục vụ luồng include
và tái sử dụng của các ứng dụng liên quan. Với executable NSF hiện tại, hãy
theo lời gọi từ `DGCompressibleFoam.C` và các interface `solver/` để xác định
đường chạy thực tế.
