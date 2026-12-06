N_SUB <- N
BASIS   <- "additive"; stopifnot(BASIS %in% c("dummy", "poly", "additive", "table"))
ALPHA0_X <- as.numeric(Sys.getenv("M6X_ALPHA0", "0.10")); ALPHA_MIN_X <- as.numeric(Sys.getenv("M6X_ALPHA_MIN", "0.01"))
CHECK_EVERY <- if (quick) 10L else 500L
COST_TYPE <- "switch"; stopifnot(COST_TYPE %in% c("none", "switch", "depart")); COST_C <- 0.1
SMOKEX <- nzchar(Sys.getenv("M6X_SMOKE"))
if(SMOKEX){ EPISODES_X <- 40L; CHECK_EVERY <- 10L; cat("[M6x 스모크]\n") }
stopifnot(SC %in% SCEN_DEF$S, CB %in% names(COMBOS), N_SUB >= 200, N_SUB <= N)
TAG0 <- sprintf("%s_%s", SC, CB); TAG <- paste0(TAG0, Sys.getenv("M6X_SUFFIX", ""))
acts <- act_of_combo(COMBOS[[CB]]); nA <- length(acts)
oc <- OC_DEF[[SC]]; exm <- EXC_DEF[[SC]]; eqm <- EQU_DEF[[SC]]$m; esg <- EQU_DEF[[SC]]$sign
W0 <- W_RUN[1]
so <- round(1000 * W0) + as.integer(sub("^S", "", SC)) + 100 * as.integer(sub("^C", "", CB))
cat(sprintf("\n[M6x 설정] %s %s | 행동 %d | 에피소드 %d | 부분표본 %d/%d | 기저 %s | α %.3f → %.3f | ε %.2f → %.2f | γ %.2f | T %d | λ %g | 평가 draw %d\n",
            SC, CB, nA, EPISODES_X, N_SUB, N, BASIS, ALPHA0_X, ALPHA_MIN_X, EPS0, EPS_MIN, GAMMA, T_STEP, BG_LAMBDA, N_EVAL))

# ---- B. 특성 ------------------------------------------------------------
lev_scaled <- function(th) sapply(LEV, function(e){ g <- ACT_GRID[[e]]; 2 * (th[[e]] - min(g)) / (max(g) - min(g)) - 1 })   # 격자 양 끝 = ±1
psi_of <- function(af){ th <- ACT[af, ]; z <- lev_scaled(th); pr <- apply(combn(4, 2), 2, function(k) z[k[1]] * z[k[2]])
  if(BASIS == "poly") c(1, z, z^2, pr)
  else { dm <- unlist(lapply(LEV, function(e){ g <- ACT_GRID[[e]]; k <- which(abs(g - th[[e]]) < 1e-9); v <- rep(0, 4); if(k > 1) v[k - 1] <- 1; v }))
         if(BASIS == "additive") c(1, dm) else c(1, dm, pr) } }
PSI_ALL <- t(sapply(acts, psi_of))
keep_col <- c(TRUE, apply(PSI_ALL[, -1, drop = FALSE], 2, function(x) diff(range(x)) > 0))   # 조합 밖 수단의 상수 열 제거
PSI <- PSI_ALL[, keep_col, drop = FALSE]; P_A <- ncol(PSI)
if(BASIS == "table"){ PSI <- diag(nA); P_A <- nA }                                    # 표형: 행동별 독립 값
STATE <- Sys.getenv("M6X_STATE", if(BASIS == "table") "tertile" else "cont"); stopifnot(STATE %in% c("cont", "tertile"))
BG_BR <- unname(GAP_BR / mean(sapply(BASE0, function(b) b$gap)))
chi_of <- if(STATE == "cont") function(bg, t) c(1, (bg - 1) / 0.3, t / T_STEP) else function(bg, t){ v <- c(0, 0, 0); v[1L + (bg >= BG_BR[1]) + (bg >= BG_BR[2])] <- 1; v }
P_S <- 3L
cat(sprintf("상태: %s%s\n", STATE, if(STATE == "tertile") sprintf(" (bg 경계 %.3f, %.3f)", BG_BR[1], BG_BR[2]) else ""))
qvals  <- function(W, chi) as.vector(PSI %*% (W %*% chi))                         # 모든 행동의 Q(s, ·)
cat(sprintf("특성: 행동 %d개 × 상태 %d개 = 가중치 %d개\n", P_A, P_S, P_A * P_S))
Z_ACT <- t(sapply(acts, function(af) lev_scaled(ACT[af, ]))); Z_BASE <- lev_scaled(BASEV)          # 행동별 수단 값(격자 양 끝 = ±1), 현상유지
dmat <- function(zp) abs(Z_ACT - matrix(zp, nA, length(zp), byrow = TRUE)) / 2                    # [행동 × 수단] 직전 조합 zp에서 바꾼 정도(0~1)
D_BASE <- dmat(Z_BASE)
cost_vec <- function(zp) switch(COST_TYPE, none = rep(0, nA), switch = COST_C * rowSums(dmat(zp)), depart = COST_C * rowSums(D_BASE))
USE_V <- COST_TYPE == "switch"                                                     # switch면 Q에 '수단별 바꾼 정도' 4개 항(가중치 v)을 더한다
qvals2 <- function(W, v, chi, zp){ q <- qvals(W, chi); if(USE_V) q + as.vector(dmat(zp) %*% v) else q }
cat(sprintf("전환 비용: %s, c = %g%s\n", COST_TYPE, COST_C, if(USE_V) " (Q에 수단별 바꾼 정도 4항 추가)" else ""))

# ---- E. 부분표본 세계 ------------------------------------------------------
G_VARS <- c("N", "XC", "BOTQ", "KEEP", "Q_HI", "Q_LO")                             # M4·M6가 전역에서 읽는 표본 크기 의존 객체
FULL <- mget(G_VARS, envir = globalenv())
set_sub <- function(idx){ assign("N", length(idx), globalenv()); assign("XC", FULL$XC[idx, , drop = FALSE], globalenv())
  for(v in c("BOTQ", "KEEP", "Q_HI", "Q_LO")) assign(v, FULL[[v]][idx], globalenv()) }
restore_full <- function() for(v in G_VARS) assign(v, FULL[[v]], globalenv())
SCH <- split(seq_len(FULL$N), d1$Y4SCHID); SCH_N <- lengths(SCH)                       # 고교 군집(1,205개, 중앙값 3명)
sub_idx <- function(){ o <- sample(length(SCH)); k <- which(cumsum(SCH_N[o]) >= N_SUB)[1]; sort(unlist(SCH[o[seq_len(k)]], use.names = FALSE)) }
reward_sub <- function(ma, m0) W0 * (ma[[exm]] - m0[[exm]]) / RNG[[oc]][[exm]] + (1 - W0) * esg * (ma[[eqm]] - m0[[eqm]]) / RNG[[oc]][[eqm]]
## 2단계(수능)까지의 시뮬레이터와 수능 지표 — M4_gcomp.R의 fast_sim·metrics·thr_of에서 수능 부분만 그대로 옮김
sim_csat <- function(env, d, theta, seeds, bg_scale = 1){
  if(bg_scale != 1) for(v in CIRC) d[[v]] <- mean(d[[v]]) + bg_scale * (d[[v]] - mean(d[[v]]))
  rs <- if(exists(".Random.seed", envir = .GlobalEnv)) get(".Random.seed", envir = .GlobalEnv) else NULL
  on.exit(if(!is.null(rs)) assign(".Random.seed", rs, envir = .GlobalEnv), add = TRUE)
  set.seed(seeds[1]); d <- sim_stage1(env, d, theta); set.seed(seeds[2]); sim_stage2(env, d, theta) }
metrics_csat <- function(d, thr){ y <- (100 + 20 * d$CSAT)[KEEP]
  c(평균 = mean(y), 중위값 = median(y), 상위3 = quantile(y, .97, names = FALSE), 상위3평균 = mean(y[y >= quantile(y, .97, names = FALSE)]),
    상위3고정 = mean(y[thr$TOP3]), 하위20 = mean(y[thr$LOW20]), R2 = r2_circ(y, XC[KEEP, , drop = FALSE]), 지니 = gini(y), MD = mdiff(y), 진입률 = mean(y[BOTQ[KEEP]] >= thr$CSAT)) }
thr_csat <- function(d0){ y0 <- (100 + 20 * d0$CSAT)[KEEP]
  list(CSAT = quantile(y0, .80, names = FALSE), LOW20 = which(y0 <= quantile(y0, .20, names = FALSE)), TOP3 = which(y0 >= quantile(y0, .97, names = FALSE))) }
# Check the actual brms draw columns independently of the simulator's RE lookup.
# Test one training world and one evaluation world outside the training pool.
if (SC == "S5") {
  ensure_eval()
  re_audit <- lapply(c(1L, N_EVAL), function(g) {
    pool_row <- EVAL$ids[g]
    env <- EVAL$env[[g]]
    col <- sprintf("r_Y4SCHID__CSAT[%s,Intercept]", as.character(d1$Y4SCHID))
    stopifnot(all(col %in% names(DR)))
    expected <- vapply(col, function(k) DR[[k]][pool_row], numeric(1), USE.NAMES=FALSE)
    mid_col <- sprintf("r_Y3SCHID__ACH3[%s,Intercept]", as.character(d1$Y3SCHID))
    stopifnot(all(mid_col %in% names(DR)))
    mid_re <- vapply(mid_col, function(k) DR[[k]][pool_row], numeric(1), USE.NAMES=FALSE)
    action <- ACT[1, ]
    seeds <- seeds_of(g)
    check_path <- function(sim) {
      d <- sim(env, d1, action, seeds)
      # Reconstruct both equations from fixed effects, original school draws and residuals.
      set.seed(seeds[1])
      ach <- eta(env$b$ACH3, d1) + mid_re + rnorm(N, 0, env$sigma["ACH3"])
      set.seed(seeds[2])
      invisible(rnorm(N)) # household income residual
      stopifnot(TUT_HURDLE)
      invisible(runif(N)) # tutoring participation
      invisible(rnorm(N)) # positive tutoring amount
      score <- eta(env$b$CSAT, d) + expected + rnorm(N, 0, env$sigma["CSAT"])
      max(abs(d$ACH3 - ach),abs(d$CSAT - score))
    }
    errors <- c(gcomp=check_path(fast_sim), qlearning=check_path(sim_csat))
    stopifnot(all(is.finite(errors)), max(errors) < 1e-10, sd(expected) > 0)
    data.frame(pool_row=pool_row, original_draw=DR$.draw[pool_row],
               students=nrow(d1), middle_schools=length(unique(d1$Y3SCHID)),
               high_schools=length(unique(d1$Y4SCHID)),
               max_abs_middle_intercept=max(abs(mid_re)), max_abs_high_intercept=max(abs(expected)),
               gcomp_max_error=errors[1], qlearning_max_error=errors[2])
  })
  write.csv(do.call(rbind,re_audit),file.path(outdir,"random_intercept_check.csv"),row.names=FALSE)
}

## 자기일관성: 전체 표본·같은 난수에서 2단계 모의 + 수능 지표 = fast_sim + metrics()$CSAT
{ thA <- ACT[acts[1], ]; dA <- fast_sim(ENVS[[1]], d1, thA, seeds = seeds_of(1), bg_scale = 1.1); dB <- sim_csat(ENVS[[1]], d1, thA, seeds_of(1), 1.1)
  stopifnot(isTRUE(all.equal(metrics(dA, THR[[1]])$CSAT, metrics_csat(dB, THR[[1]]))))
  d0B <- sim_csat(ENVS[[1]], d1, theta_base(), seeds_of(1)); stopifnot(isTRUE(all.equal(thr_csat(d0B), THR[[1]][c("CSAT", "LOW20", "TOP3")])))
  cat("자기일관성: 2단계 모의의 수능 지표 = fast_sim + metrics (전체 표본, 환경 1)
") }
## 현상유지 기준 세계 풀: 환경 i마다 K_WORLD개 (고교 군집 부분표본, 난수 3개, 기준 지표·격차·문턱)
K_WORLD <- if (quick) 2L else 100L; if(SMOKEX) K_WORLD <- 5L
##   (평가 사후표본 수 M6_EVAL_DRAWS만 바꿔 다시 평가할 때. 평가는 공통난수라 학습 쪽 난수 상태와 무관하다: 같은 표본 수로 돌리면 학습 실행의 M6x_rets와 같은 값이 나온다)
FIT_DIR <- Sys.getenv("M6X_EVAL_ONLY"); EVAL_ONLY <- nzchar(FIT_DIR)
if(!EVAL_ONLY){
set.seed(TRAIN_SEED + so + 11); tw <- Sys.time()
WORLDS <- lapply(seq_len(S_POOL), function(i) lapply(seq_len(K_WORLD), function(k){ idx <- sub_idx(); sd3 <- sample.int(1e6, 3)
  set_sub(idx); on.exit(restore_full(), add = TRUE)
  d0 <- sim_csat(ENVS[[i]], d1[idx, ], theta_base(), sd3, 1); thr <- thr_csat(d0)
  list(idx = idx, seeds = sd3, thr = thr, m0 = metrics_csat(d0, thr), gap0 = gap_of(d0)) }))
cat(sprintf("기준 세계 풀: 환경 %d × %d = %d개 (학생 %.0f명 평균, %.1f분)
", S_POOL, K_WORLD, S_POOL * K_WORLD, mean(unlist(lapply(WORLDS, function(w) sapply(w, function(x) length(x$idx))))), as.numeric(difftime(Sys.time(), tw, units = "mins"))))
}
sub_step <- function(i, af, bg, k){                                                 # 기준 세계 k와 같은 부분표본·같은 난수로 행동(bg)의 세계를 모의
  w <- WORLDS[[i]][[k]]; set_sub(w$idx); on.exit(restore_full(), add = TRUE)
  da <- sim_csat(ENVS[[i]], d1[w$idx, ], ACT[af, ], w$seeds, bg); ma <- metrics_csat(da, w$thr); ga <- gap_of(da)
  list(r = reward_sub(ma, w$m0), gap = ga, gap0 = w$gap0, d_exc = ma[[exm]] - w$m0[[exm]], d_eq = esg * (ma[[eqm]] - w$m0[[eqm]])) }
bg_next <- function(gap, gap0) min(BG_CLIP[2], max(BG_CLIP[1], 1 + BG_LAMBDA * (gap / gap0 - 1)))
# ---- 정책 지도: bg 격자 × t 에서의 탐욕 행동 (상태 의존성 진단) ----------------
BG_MAP <- seq(BG_CLIP[1], BG_CLIP[2], by = 0.025)
policy_map <- function(W, v = NULL) sapply(seq_len(T_STEP), function(t) sapply(BG_MAP, function(b) which.max(qvals2(W, v, chi_of(b, t), Z_BASE))))   # [bg × t], 직전 조합 = 현상유지일 때

# ---- A + E + B 학습 ------------------------------------------------------
train_fa <- function(){
  W <- matrix(0, P_A, P_S); v <- rep(0, length(LEV)); set.seed(TRAIN_SEED + so)
  curve <- numeric(EPISODES_X); tdm <- numeric(EPISODES_X); wn <- numeric(0); pol_stab <- numeric(0); prev_map <- NULL; t0 <- Sys.time()
  for(ep in seq_len(EPISODES_X)){
    i <- sample(S_POOL, 1); eps <- max(EPS_MIN, EPS0 * (1 - ep / EPISODES_X)); a0 <- max(ALPHA_MIN_X, ALPHA0_X * (1 - ep / EPISODES_X))
    bg <- 1; ret <- 0; disc <- 1; ad <- 0; zp <- Z_BASE                                     # 첫 세대는 현상유지에서 출발
    for(t in seq_len(T_STEP)){
      chi <- chi_of(bg, t); q <- qvals2(W, v, chi, zp)
      a <- if(runif(1) < eps) sample.int(nA, 1) else which.max(q)
      out <- sub_step(i, acts[a], bg, sample.int(K_WORLD, 1))
      rr <- out$r - cost_vec(zp)[a]                                                          # 비용을 뺀 보상(비용 없음이면 그대로)
      bg2 <- bg_next(out$gap, out$gap0)
      target <- if(t < T_STEP) rr + GAMMA * max(qvals2(W, v, chi_of(bg2, t + 1), Z_ACT[a, ])) else rr      # 마지막 세대는 종결
      delta <- target - q[a]
      da <- if(USE_V) dmat(zp)[a, ] else 0
      nrm <- sum(PSI[a, ]^2) * sum(chi^2) + sum(da^2)
      W <- W + (a0 / nrm) * delta * (PSI[a, ] %o% chi)                                       # 정규화 LMS 반경사 갱신
      if(USE_V) v <- v + (a0 / nrm) * delta * da
      if(!all(is.finite(W)) || !all(is.finite(v))) stop("가중치 발산 (ep ", ep, ")")
      ad <- ad + abs(delta); ret <- ret + disc * rr; disc <- disc * GAMMA; bg <- bg2; zp <- Z_ACT[a, ] }
    curve[ep] <- ret; tdm[ep] <- ad / T_STEP
    if(ep %% CHECK_EVERY == 0 || ep == EPISODES_X){
      m <- policy_map(W, v); pol_stab <- c(pol_stab, if(is.null(prev_map)) NA else mean(m == prev_map)); prev_map <- m; wn <- c(wn, sqrt(sum(W^2))) }
    if(ep %% max(1, EPISODES_X %/% 10) == 0) cat(sprintf("    ep %d/%d  이동평균 수익 %.3f  |δ| %.3f  ε=%.2f  α=%.3f  ‖W‖=%.2f  정책안정 %s  %.1f분\n", ep, EPISODES_X, mean(tail(curve[1:ep], 200)), mean(tail(tdm[1:ep], 200)), eps, a0, sqrt(sum(W^2)), ifelse(length(pol_stab), sprintf("%.2f", tail(pol_stab, 1)), "NA"), as.numeric(difftime(Sys.time(), t0, units = "mins")))) }
  list(W = W, v = v, curve = curve, td = tdm, wnorm = wn, pol_stab = pol_stab, map = policy_map(W, v), minutes = as.numeric(difftime(Sys.time(), t0, units = "mins"))) }

gen_episode_fa <- function(policy, i, pool = "eval"){
  if(pool == "eval"){ env <- EVAL$env[[i]]; thr <- EVAL$thr[[i]]; b0 <- EVAL$b0[[i]] } else { env <- ENVS[[i]]; thr <- THR[[i]]; b0 <- BASE0[[i]] }
  gap_prev <- b0$gap; rows <- vector("list", T_STEP); ret <- 0; ret_c <- 0; disc <- 1; zp <- Z_BASE
  for(t in seq_len(T_STEP)){
    bg <- bg_of(gap_prev, b0$gap); a <- policy(bg, t, zp); af <- acts[a]; th <- ACT[af, ]
    out <- run_step(env, thr, i, th, bg); r <- reward_of(out, b0, W0, oc, exm, eqm, esg)
    mv <- sum(dmat(zp)[a, ]); cs <- cost_vec(zp)[a]
    rows[[t]] <- data.frame(t = t, rep = i, bg_scale = bg, a = a, a_full = af, reward = r, cost = cs, move = mv, gap = out$gap, gap_prev = gap_prev,
                            d_exc = out$m[[oc]][[exm]] - b0$m[[oc]][[exm]], d_eq = esg * (out$m[[oc]][[eqm]] - b0$m[[oc]][[eqm]]), t(th),
                            t(setNames(as.numeric(out$m[[oc]][MET6]), paste0("m_", MET6_ASCII))))
    ret <- ret + disc * r; ret_c <- ret_c + disc * (r - cs); disc <- disc * GAMMA; gap_prev <- out$gap; zp <- Z_ACT[a, ] }
  list(df = bind_rows(rows), ret = ret, ret_c = ret_c) }
eval_fa <- function(policy){ ensure_eval(); rets <- rets_c <- numeric(N_EVAL); traj <- vector("list", N_EVAL)
  for(g in seq_len(N_EVAL)){ e <- gen_episode_fa(policy, g); e$df$draw <- EVAL$ids[g]; traj[[g]] <- e$df; rets[g] <- e$ret; rets_c[g] <- e$ret_c }
  list(rets = rets, rets_c = rets_c, traj = bind_rows(traj)) }
move_stats <- function(tr){ tr <- tr[order(tr$rep, tr$t), ]; ch <- tr$move > 1e-9                  # 평가 표본별: 바꾼 세대 수, 마지막으로 바꾼 세대, 바꾼 거리 합
  per <- split(data.frame(t = tr$t, ch = ch, mv = tr$move), tr$rep)
  c(n_change = mean(sapply(per, function(x) sum(x$ch))), last_change_t = mean(sapply(per, function(x) if(any(x$ch)) max(x$t[x$ch]) else 0)), total_move = mean(sapply(per, function(x) sum(x$mv)))) }
