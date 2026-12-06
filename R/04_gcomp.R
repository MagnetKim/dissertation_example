suppressPackageStartupMessages({library(dplyr); library(tidyr); library(ggplot2)})
SEED <- 20260904
T_STEP <- 10L
GAMMA <- 0.9
EPS0 <- 0.30; EPS_MIN <- 0.10
TRAIN_SEED <- SEED
S_POOL <- if (quick) 2L else 20L
N_EVAL <- nrow(DR)
BG_CLIP <- c(.7,1.4); BG_LAMBDA <- 1
W_RUN <- 0.5

ACT_GRID <- ACT_GRID_RL                                              # M4에 정의. 바뀌면 M6t 결과표를 다시 만들어야 한다(load_tables가 검사)
stopifnot(identical(names(ACT_GRID), LEV))
ACT <- as.matrix(expand.grid(ACT_GRID)); NA_FULL <- nrow(ACT)        # 625 × 4 (원단위)
NL  <- length(LEV)
IS_BASE <- sapply(LEV, function(e) abs(ACT[, e] - BASEV[[e]]) < 1e-9)
A_BASE  <- which(rowSums(IS_BASE) == NL)                             # 현상유지 행
stopifnot(length(A_BASE) == 1)
COMBOS <- list(C11=LEV)
act_of_combo <- function(cb){ off <- setdiff(LEV, cb)                 # 조합 밖 수단 = 현상유지 → 전체 격자 번호
  which(rowSums(!IS_BASE[, off, drop = FALSE]) == 0) }
SCEN_DEF <- subset(SCEN_DEF, S %in% c("S5","S6","S8","S9"))
EXC_DEF <- setNames(as.list(SCEN_DEF$exc), SCEN_DEF$S)
EQU_DEF <- setNames(lapply(seq_len(nrow(SCEN_DEF)), function(j) list(m = SCEN_DEF$eq[j], sign = SCEN_DEF$eq_sign[j])), SCEN_DEF$S)
OC_DEF  <- setNames(as.list(rep("CSAT", nrow(SCEN_DEF))), SCEN_DEF$S)
DRAW_SEED <- as.integer(Sys.getenv("M6_DRAW_SEED", SEED)); DRAW_TAG <- if(DRAW_SEED != SEED) sprintf("_seed%d", DRAW_SEED) else ""
set.seed(DRAW_SEED); IDS <- sample(nrow(DR), S_POOL); verify_env(IDS[1]); ENVS <- lapply(IDS, build_env)
seeds_of <- function(i) c(1000, 2000, 3000) + i
THR <- lapply(seq_len(S_POOL), function(i) thr_of(fast_sim(ENVS[[i]], d1, seeds = seeds_of(i))))
Q_HI <- d1$lY3HINC >= quantile(d1$lY3HINC, .75); Q_LO <- d1$lY3HINC <= quantile(d1$lY3HINC, .25)
gap_of <- function(d) mean(d$CSAT[Q_HI]) - mean(d$CSAT[Q_LO])
run_step <- function(env, thr, i, theta, bg_scale = 1){
  d <- fast_sim(env, d1, theta, seeds = seeds_of(i), bg_scale = bg_scale); list(m = metrics(d, thr), gap = gap_of(d)) }
BASE0 <- lapply(seq_len(S_POOL), function(i) run_step(ENVS[[i]], THR[[i]], i, theta_base()))   # 현상유지 (관측 배경)
EVAL <- NULL
eval_ids <- function(n = N_EVAL){
  eids <- IDS[seq_len(min(n, S_POOL))]
  if(n > S_POOL){ set.seed(DRAW_SEED + 48L); eids <- c(eids, sample(setdiff(seq_len(nrow(DR)), IDS), n - S_POOL)) }
  eids }
ensure_eval <- function(){
  if(!is.null(EVAL)) return(invisible())
  eids <- eval_ids(N_EVAL)
  env <- c(ENVS, lapply(eids[-seq_len(min(N_EVAL, S_POOL))], build_env))[seq_len(N_EVAL)]
  thr <- c(THR, lapply(seq_len(N_EVAL)[-seq_len(S_POOL)], function(i) thr_of(fast_sim(env[[i]], d1, seeds = seeds_of(i)))))[seq_len(N_EVAL)]
  b0  <- c(BASE0, lapply(seq_len(N_EVAL)[-seq_len(S_POOL)], function(i) run_step(env[[i]], thr[[i]], i, theta_base())))[seq_len(N_EVAL)]
  EVAL <<- list(ids = eids, env = env, thr = thr, b0 = b0)
  cat("평가 draw 풀:", N_EVAL, "(학습 풀과 겹침", min(N_EVAL, S_POOL), ")\n") }
cat("Scenarios S5/S6/S8/S9 | policies", NA_FULL, "| training draws", S_POOL, "| evaluation draws", N_EVAL, "| generations", T_STEP, "\n")
scan_th <- c(list(BASEV), unlist(lapply(LEV, function(e){ lo <- BASEV; lo[e] <- min(ACT_GRID[[e]]); hi <- BASEV; hi[e] <- max(ACT_GRID[[e]]); list(lo, hi) }), recursive = FALSE))
SCAN <- lapply(seq_len(min(6, S_POOL)), function(i) lapply(scan_th, function(th) run_step(ENVS[[i]], THR[[i]], i, th)))
rng_of <- function(oc){ M <- do.call(rbind, lapply(SCAN, function(si) do.call(rbind, lapply(si, function(x) x$m[[oc]]))))
  sapply(MET, function(m){ r <- diff(range(M[, m])); if(r < 1e-9) 1 else r }) }
RNG  <- list(CSAT = rng_of("CSAT"))
GAPS <- unlist(lapply(SCAN, function(si) sapply(si, `[[`, "gap"))); GAP_BR <- quantile(GAPS, c(1/3, 2/3))
s_idx <- function(gap) 1L + (gap >= GAP_BR[1]) + (gap >= GAP_BR[2])
bg_of <- function(gap_prev, gap_obs) min(BG_CLIP[2], max(BG_CLIP[1], 1 + BG_LAMBDA * (gap_prev / gap_obs - 1)))   # λ = 1이면 gap_prev / gap_obs
