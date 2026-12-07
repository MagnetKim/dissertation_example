# 원 분석 코드 발췌

논문 분석에 실제로 사용한 코드에서 주요 계산 부분을 옮겨 놓았습니다. 원자료를 다루는 부분은 공개할 수 없어 이 저장소의 예제 코드는 합성자료에 맞게 다시 정리하였는데, 두 코드가 같은 계산을 하고 있는지 비교해 보실 수 있도록 원래 코드의 해당 부분을 그대로 실었습니다. 변수 이름과 주석도 원래 코드 그대로입니다.

첫 블록은 논문에서 다중대체한 자료 여러 벌에 경로모형을 적합하는 부분입니다. 공개 예제는 결측이 없는 합성자료 한 벌에 같은 경로모형을 적합합니다.

## 경로모형 적합

~~~r
fit <- brm_multiple(full_f, data = frames, prior = pri_A,
                    chains = CH, iter = IT, warmup = WU, cores = CORES,
                    seed = 20260904, backend = BACKEND, combine = TRUE, save_warmup = SAVE_WU)
saveRDS(frames, paste0("frames_fit", TAG, ".rds")); saveRDS(d1, paste0("d_m1", TAG, ".rds")); saveRDS(fit, paste0("fit_M2", TAG, ".rds"))
~~~

## 사후표본 풀 추출

적합한 모형에서 사후표본 2,000개를 무작위로 뽑아 저장하고, 이후 단계에서는 이 표본 풀을 읽어 사용합니다.

~~~r
if((isTRUE(getOption("M4_library_mode")) || SMOKE4 || !is.na(IMP_K) || nzchar(Sys.getenv("M4_POOL"))) && file.exists(POOL)){
  DR <- readRDS(POOL); fit <- NULL
} else {
  fit <- readRDS("fit_M2.rds"); DR <- as_draws_df(fit)
  if(!file.exists(POOL)){ set.seed(20260904); saveRDS(DR[sort(sample(nrow(DR), min(2000, nrow(DR)))), ], POOL); cat("저장:", POOL, "\n") }
  if(isTRUE(getOption("M4_library_mode"))){ DR <- readRDS(POOL); rm(fit); fit <- NULL; invisible(gc()) } }
~~~

## 학교 평균 성취의 균등화

고교별 중3 평균 성취를 φ만큼 전체 평균 쪽으로 당기고, 직업계고·특목자사고 비율을 목표값에 맞추어 학생의 고교유형을 다시 뽑는 부분입니다.

~~~r
  d$ACH3     <- eta(env$b$ACH3, d, env$re$ACH3, "Y3SCHID") + rnorm(N, 0, env$sigma["ACH3"])
  d$ACH3_bar <- gmean(d$ACH3, d$Y3SCHID); d$ACH3_wc <- d$ACH3 - d$ACH3_bar
  d$ACH3_hsbar <- gmean(d$ACH3, d$Y4SCHID)
  if(th[["phi"]] != 0) d$ACH3_hsbar <- (1 - th[["phi"]]) * d$ACH3_hsbar + th[["phi"]] * mean(d$ACH3_hsbar)
  d$ACH3_hswc <- d$ACH3 - d$ACH3_hsbar
  ev <-exp(eta(env$b$hvoc, d, env$re$hvoc, "Y3SCHID")); es <- exp(eta(env$b$hspec, d, env$re$hspec, "Y3SCHID"))
  P  <- cbind(gen = 1, voc = ev, spec = es); P <- P / rowSums(P)
  if(RETARGET_MODE == "odds") P <- retarget_odds(P, c(voc = th[["voc"]], spec = th[["spe"]]))
  else { P <- retarget_prob(P, "voc",  "gen", th[["voc"]]); P <- retarget_prob(P, "spec", "gen", th[["spe"]]) }
  d$HSTYPE <- factor(rcat(P, c("gen","voc","spec")), levels = c("gen","voc","spec"))
~~~

## 학습 환경 선택

사후표본 풀에서 학습에 사용할 환경을 뽑고, 각 환경의 현상유지 결과와 소득 상·하위 사분위 간 수능 격차를 계산합니다.

~~~r
DRAW_SEED <- as.integer(Sys.getenv("M6_DRAW_SEED", SEED)); DRAW_TAG <- if(DRAW_SEED != SEED) sprintf("_seed%d", DRAW_SEED) else ""
set.seed(DRAW_SEED); IDS <- sample(nrow(DR), S_POOL); verify_env(IDS[1]); ENVS <- lapply(IDS, build_env)
seeds_of <- function(i) c(1000, 2000, 3000) + i
THR <- lapply(seq_len(S_POOL), function(i) thr_of(fast_sim(ENVS[[i]], d1, seeds = seeds_of(i))))
Q_HI <- d1$lY3HINC >= quantile(d1$lY3HINC, .75); Q_LO <- d1$lY3HINC <= quantile(d1$lY3HINC, .25)
gap_of <- function(d) mean(d$CSAT[Q_HI]) - mean(d$CSAT[Q_LO])
run_step <- function(env, thr, i, theta, bg_scale = 1){
  d <- fast_sim(env, d1, theta, seeds = seeds_of(i), bg_scale = bg_scale); list(m = metrics(d, thr), gap = gap_of(d)) }
BASE0 <- lapply(seq_len(S_POOL), function(i) run_step(ENVS[[i]], THR[[i]], i, theta_base()))   # 현상유지 (관측 배경)
~~~

## 모의 결과에서 보상 계산

현상유지 세계와 같은 표본·같은 난수로 정책 세계를 모의하여 보상을 계산하고, 수능 격차로 다음 세대의 배경 분산 배수를 정합니다.

~~~r
sub_step <- function(i, af, bg, k){                                                 # 기준 세계 k와 같은 부분표본·같은 난수로 행동(bg)의 세계를 모의
  w <- WORLDS[[i]][[k]]; set_sub(w$idx); on.exit(restore_full(), add = TRUE)
  da <- sim_csat(ENVS[[i]], d1[w$idx, ], ACT[af, ], w$seeds, bg); ma <- metrics_csat(da, w$thr); ga <- gap_of(da)
  list(r = reward_sub(ma, w$m0), gap = ga, gap0 = w$gap0, d_exc = ma[[exm]] - w$m0[[exm]], d_eq = esg * (ma[[eqm]] - w$m0[[eqm]])) }
bg_next <- function(gap, gap0) min(BG_CLIP[2], max(BG_CLIP[1], 1 + BG_LAMBDA * (gap / gap0 - 1)))
~~~

## Q-learning 갱신

한 에피소드(10세대) 동안 조합을 고르고, 전환 비용을 뺀 보상으로 행동가치의 가중치를 갱신합니다. 학습률은 특성 크기로 나누어 정규화합니다.

~~~r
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
~~~
