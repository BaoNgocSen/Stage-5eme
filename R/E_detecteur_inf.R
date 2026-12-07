sim_changepointPP <- function(tau0, lambda, t_final) {
  
  N_minus <- rpois(n = 1, lambda = lambda[1] * tau0)
  N_plus  <- rpois(n = 1, lambda = lambda[2] * (t_final - tau0))
  
  time_minus <- sort(runif(n = N_minus, min = 0, max = tau0))
  time_plus  <- sort(runif(n = N_plus, min = tau0, max = t_final))
  
  
  out <- data.frame(
    time  = c(time_minus, time_plus),
    state = as.factor(c(rep(0, N_minus), rep(1, N_plus)))
  )
  return(out)
}

#  Trích xuất khoảng cách giữa các sự kiện (Exponential)
get_interarrivals <- function(time) {
  diff(c(0, time))
}

# Hàm 2: Tính log(sum(exp(v))) chống tràn số
logsumexp <- function(v) {
  m <- max(v)
  m + log(sum(exp(v - m)))
}

# Hàm 3: Tính giá trị mục tiêu Phi(r), đạo hàm bậc 1 (grad) và bậc 2 (hess)
eval_phi_derivs <- function(r, n, S, log_C) {
  l    <- log_C + r * S - n * log(r)
  phi  <- logsumexp(l)
  p    <- exp(l - phi)
  
  g    <- S - n / r
  h    <- n / (r^2)
  
  grad <- sum(p * g)
  hess <- sum(p * h) + sum(p * (g - grad)^2)
  
  list(phi = phi, grad = grad, hess = hess)
}

# Hàm 4: Tìm cực tiểu inf_{r > 0} Phi(r) bằng thuật toán Safeguarded Newton
find_inf_newton <- function(X_sub, alpha0 = 1, beta0 = 1, tol = 1e-8, max_iter = 50) {
  
  k <- length(X_sub)   # Tổng số sự kiện đang xét tính đến hiện tại (X_1, ..., X_k)
  n <- k:1    # Vector độ dài các đoạn n_{s:k} = k - s + 1 (từ k giảm về 1)
  S <- rev(cumsum(rev(X_sub)))# Vector tổng các đoạn S_{s:k} = X_s + ... + X_k (tính bằng tổng tích lũy ngược)
  
  # Tính phần hằng số logarit c_{s:k} không phụ thuộc vào r (dùng lgamma cho log(Gamma))
  log_C <- alpha0 * log(beta0) - lgamma(alpha0) +
    lgamma(n + alpha0) - (n + alpha0) * log(S + beta0)
  
  a <- min(n / S)   # Biên trái r_min của đoạn chắc chắn chứa nghiệm tối ưu r*
  b <- max(n / S)    # Biên phải r_max của đoạn chắc chắn chứa nghiệm tối ưu r*
  
  # Trường hợp biên (vd k = 1 khiến a == b): không cần lặp, tính thẳng Phi(a) và trả về
  if (b - a < tol) return(eval_phi_derivs(a, n, S, log_C)$phi)
  
  r <- (a + b) / 2         # Khởi tạo điểm bắt đầu ở chính giữa đoạn [a, b]
  
  for (iter in 1:max_iter) {  # Vòng lặp tối ưu (tối đa max_iter lần)
    res <- eval_phi_derivs(r, n, S, log_C) # Tính đồng thời Phi(r), đạo hàm bậc 1 (grad) và bậc 2 (hess)
    
    # Điều kiện dừng: đạo hàm đủ gần 0 HOẶC khoảng rào chắn [a, b] đã đủ hẹp -> trả về Phi(r)
    if (abs(res$grad) < tol || (b - a) < tol) return(res$phi)
    
    # Thu hẹp rào chắn [a, b]: nếu grad > 0 thì nghiệm nằm bên trái r (kéo b về r); ngược lại kéo a lên r
    if (res$grad > 0) b <- r else a <- r
    
    r_new <- r - res$grad / res$hess      # Thử bước nhảy Newton
    
    # Rào chắn an toàn (Safeguard): nếu bước Newton bị văng ra ngoài (a, b) thì thay bằng bước chia đôi
    if (r_new <= a || r_new >= b) r_new <- (a + b) / 2
    
    r <- r_new                            # Cập nhật r cho vòng lặp kế tiếp
  }
  
  eval_phi_derivs(r, n, S, log_C)$phi  # Nếu hết max_iter vòng mà chưa thoát, trả về Phi(r) tại điểm cuối
}

# Hàm 5: Chạy detector kiểm tra định kỳ theo từng ngày (từ ngày 1 đến t_final)
run_daily_arl_detector <- function(out, t_final, A, alpha0 = 1, beta0 = 1, tol = 1e-8, max_iter = 50) {
  
  X <- get_interarrivals(out$time)  # Chuyển chuỗi thời điểm sự kiện sang vector khoảng cách Exponential
  log_A <- log(A)           # Quy đổi ngưỡng dừng A sang miền logarit
  log_D <- rep(NA, t_final)  # Mảng rỗng (toàn NA) để lưu giá trị log(D_t^ARL) của từng ngày
  k_prev <- 0     # Biến nhớ số sự kiện đã xảy ra tính đến hết ngày hôm trước
  
  for (d in 1:t_final) {   # Duyệt lần lượt từng ngày d = 1, 2, ..., t_final
    k_d <- sum(out$time <= d) # Đếm tổng số sự kiện đã xảy ra tính đến hết ngày d
    if (k_d == 0) next  # Nếu chưa có sự kiện nào xảy ra thì bỏ qua, sang ngày tiếp theo
    
    if (k_d == k_prev) {   # Nếu ngày d không có thêm sự kiện mới nào so với ngày d-1:
      log_D[d] <- log_D[d - 1]    # giữ nguyên giá trị thống kê hôm qua (khỏi tính lại)
      next    # rồi chuyển sang ngày tiếp theo
    }
    
    # Nếu có sự kiện mới: đưa lát cắt X[1:k_d] vào hàm 4 để tính log(D_k^ARL) của ngày d
    log_D[d] <- find_inf_newton(X[1:k_d], alpha0, beta0, tol , max_iter )
    k_prev <- k_d                         # Cập nhật lại số sự kiện đã xử lý
    
    if (log_D[d] >= log_A) {              # Kiểm tra điều kiện dừng: nếu vượt ngưỡng log(A)
      return(list(detected_day = d, log_D = log_D)) # Dừng ngay và trả về ngày phát hiện + lịch sử log_D
    }
  }
  
  list(detected_day = NA, log_D = log_D)  # Nếu chạy hết t_final ngày vẫn chưa vượt ngưỡng, trả về NA
}