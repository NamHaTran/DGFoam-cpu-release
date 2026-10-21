# CPU: thêm một phương trình vào solver có sẵn

Thư mục này là ví dụ mở rộng hệ NSF bằng một phương trình scalar. Tài liệu
chỉ mô tả phần cần bổ sung; luồng giải NSF và các khái niệm DoF/Gauss/residual
được giải thích trong [DGCompressibleFoam](../DGCompressibleFoam/README.md).

Ví dụ hiện có giải thêm

$$
\partial_t(\rho s)+\nabla\cdot(\rho s\mathbf U)
=\nabla\cdot(\rho D_s\nabla s),\qquad q_s=\rho s.
$$

`rhos` là ẩn bảo toàn, `s` là biến nguyên thủy. Có thể dùng cấu trúc này để
thêm một scalar thứ hai: tạo bộ tên mới và lặp lại các điểm nối dưới đây,
giữ nguyên phương trình đã có. Ví dụ này vận chuyển scalar thụ động, không
tự tạo phản hồi vào EOS hoặc phương trình năng lượng.

## 1. Tạo các trường mới

Trong [createAdditionalConservativeFields.H](createAdditionalConservativeFields.H)
tạo:

| Trường | Kiểu | DoF | Cách dùng |
| --- | --- | --- | --- |
| `rhos` | `dgField<scalar>` | Có | Đọc trạng thái đầu, tiến thời gian và ghi nghiệm |
| `SRhos` | `dgField<vector>` | Có | Phép chiếu gradient `grad(rhos)`; không tiến thời gian |

Trong [createAdditionalPrimitiveFields.H](createAdditionalPrimitiveFields.H)
tạo:

| Trường | Kiểu | DoF | Cách dùng |
| --- | --- | --- | --- |
| `s` | `dgField<scalar>` | Không | Khôi phục `rhos/rho` tại Gauss |
| `gradS` | `dgField<vector>` | Không | Gradient nguyên thủy dùng trong thông lượng khuếch tán |

Dùng các constructor hiện có làm mẫu. `dimDensity` cho `rhos` và `dimless`
cho `s` phù hợp với scalar không thứ nguyên này; chọn dimensions phù hợp nếu
biến mới có đơn vị khác. Dimensions trong constructor này phục vụ mean field.

## 2. Đăng ký trường trước khi tạo các bộ giải

[createDGFields.H](createDGFields.H) bổ sung các trường vào nhóm NSF:

```cpp
const label rhosFieldId = consFields.registerField(rhos);
consGradFields.registerField(rhosFieldId, SRhos);

const label sFieldId = primFields.registerField(s);
primGradFields.registerField(sFieldId, gradS);
```

Giữ cùng ID giữa một trường và gradient của nó. Thực hiện đăng ký trước
khi tạo thermo/BC và trước `readSolverSettings.H`.

Luồng CPU hiện tại đăng ký toàn bộ `stateFields.conservative` vào `timeDisc`
và toàn bộ `stateFields.conservativeGrad` vào `massProjection`. Vì vậy trường
mới trong các context này được đưa vào RK/phép chiếu mà không cần viết một
bộ tích phân riêng. `s` và `gradS` không được đăng ký làm ẩn thời gian.

Đăng ký chỉ giúp hạ tầng tìm và xử lý trường; nó không định nghĩa quan hệ
`s = rhos/rho`, không tạo thông lượng và không tự thêm điều kiện biên mới.

## 3. Viết quan hệ khôi phục biến và gradient

[updatePassiveScalarPrimitive.H](updatePassiveScalarPrimitive.H) thực hiện

$$
s=\frac{q_s}{\rho}.
$$

[updatePassiveScalarGradient.H](updatePassiveScalarGradient.H) thực hiện

$$
\nabla s=\frac{S_{q_s}-sS_\rho}{\rho}.
$$

Với một biến mới, viết các quan hệ vật lý tương ứng. Dùng `dg::assign` trên
`GaussField` để cập nhật cả dữ liệu trong cell và trên mặt theo mẫu sẵn có.

Nối chúng vào các vị trí sau:

| Vị trí | Cần bổ sung |
| --- | --- |
| [createDGFields.H](createDGFields.H) | Khôi phục biến nguyên thủy ban đầu và đồng bộ |
| [updateBC.H](updateBC.H) | Khôi phục biến nguyên thủy sau khi ghost/boundary state thay đổi |
| [solveAuxiliaryEqn.H](solveAuxiliaryEqn.H) | Sau phép chiếu gradient bảo toàn, khôi phục gradient nguyên thủy |
| [advanceStage.H](advanceStage.H) | Sau RK/limiter và đồng bộ bảo toàn, khôi phục biến nguyên thủy mới |

`solveConservativeGradientContext.H` đã duyệt các cặp bảo toàn/gradient được
đăng ký, nên không cần viết lại phép tích phân DG để tính `SRhos`.
Phần xử lý gradient biên trong `updatePassiveScalarGradient.H` vẫn cần giữ:
thông lượng khuếch tán dùng cả trạng thái gradient tại biên vật lý.

## 4. Viết residual của phương trình mới

File mẫu là
[stateResiduals/assembleScalarEqnResiduals.H](stateResiduals/assembleScalarEqnResiduals.H).
Trong mỗi cell, nó lấy `rhosG`, `UG`, `rhoG`, `gradSG`, rồi tạo hai thông lượng:

```cpp
// Fc = rhos*U
dg::expr(rhosG)*dg::expr(UG)

// Fd = -rho*D_s*grad(s), vì diffusion được đưa sang vế trái
-sD*dg::expr(rhoG)*dg::expr(gradSG)
```

Đây là các biểu thức để đưa vào `dg::evaluate<vector>(..., cellI, &dgMesh)`.
Sau đó làm theo file mẫu:

1. Tạo `dgConvectiveTerm<scalar, vector>` với `equationType::scalarTransport`.
2. Tạo `dgDiffusiveTerm<scalar, vector>` với thông lượng âm ở trên.
3. Gọi `updateFlux()` cho các term mặt.
4. Gom các term vào `dgResidual<scalar, vector>` và gọi `calcResidual()`.
5. Chuyển residual tới **đúng tên ẩn bảo toàn**:

```cpp
timeDisc.addResidual("rhos", cellI, sRes.R());
```

Thêm file phương trình vào vòng cell trong
[stateResiduals/assembleStageResiduals.H](stateResiduals/assembleStageResiduals.H),
cùng vị trí với các phương trình khối lượng/động lượng/năng lượng.
Không tự nhân `deltaT` hoặc tự cập nhật DoF ở đây.

Nếu phương trình có nguồn `S_s`, tạo `dgSourceTerm<scalar>` từ giá trị nguồn
tại Gauss và `addTerm` trước `calcResidual()`. Nguồn phải ứng với phương trình
của `rhos`; ví dụ tốc độ sinh trên một đơn vị khối lượng phải nhân thêm `rho`.

## 5. Bổ sung hệ số, flux, điều kiện đầu và biên

Ví dụ hiện có đọc `diffusivity` từ `constant/scalarTransportProperties` bằng
`get<scalar>`. Thêm hệ số của phương trình mới tại bước tạo trường/cấu hình,
rồi truyền vào biểu thức; nếu hệ số phụ thuộc nghiệm, phải cập nhật theo
trạng thái đang dùng để tính residual.

Hai tên term hiện tại là `scalarConvTerm` và `scalarDiffTerm`. Numerical flux
được tra bằng `scalarConvTermFlux`, `scalarDiffTermFlux` trong `fluxSchemes`
của `system/dgSchemes`. Với phương trình thứ hai, chọn tên riêng và bổ sung
cấu hình phù hợp theo cùng mẫu.

Chuẩn bị hệ số DG ban đầu của ẩn mới theo định dạng `<tên>_dofN`, ví dụ
`rhos_dof0`, `rhos_dof1`, ... theo bậc đa thức. `s` được khôi phục; không dùng
file `s` thay cho việc khởi tạo `rhos`.

Kiểm tra mô hình trong `constant/boundaryConditions` có xử lý trường bổ sung
theo điều kiện vật lý mong muốn hay không. Với diffusion cần cả trạng thái
bảo toàn và gradient mặt phù hợp. Nếu mô hình hiện có không biểu diễn được
điều kiện mới, bổ sung mô hình biên thay vì gán lại giá trị biên trong residual.

Giới hạn CFL chung hiện tại không tự thêm một giới hạn riêng theo `sD` chỉ
vì có thêm scalar. Khi dùng diffusion tường minh mới, bổ sung/đánh giá giới
hạn bước thời gian tương ứng. Limiter của `rho/E` cũng không tự bảo đảm
`s` nằm trong một khoảng cho trước.

## 6. Phần nào được tái sử dụng?

[DGCompressibleScalarTransportFoam.C](DGCompressibleScalarTransportFoam.C)
hiện dùng các khối `include` cho vòng giải. Các phương trình NSF được lấy từ
solver nền qua include path trong [Make/options](Make/options); các thành phần
lưới, RK, phép chiếu, flux và đồng bộ nằm ở `src`.

Thêm scalar theo mẫu này cần bổ sung trường, closure, residual và cấu hình;
không cần sao chép hoặc sửa thuật toán RK. Giữ hai lượt toàn miền trong
`advanceStage.H`: cập nhật toàn bộ DoF trước, rồi mới nội suy/lưu trạng thái.

Nếu thêm header trong cùng luồng `include`, nối nó ở các vị trí trên. Nếu
tách thành source `.C` độc lập, bổ sung source vào [Make/files](Make/files)
và [CMakeLists.txt](CMakeLists.txt).

Để kiểm tra một mở rộng, dùng trạng thái đồng nhất, vận chuyển scalar,
khuếch tán có nghiệm tham chiếu và cân bằng tích phân nguồn/biên; kiểm tra
thêm serial/MPI nếu chạy phân miền. Đây là các phép kiểm tra đề nghị sau
khi triển khai phương trình, không phải kết quả kiểm thử của tài liệu này.
