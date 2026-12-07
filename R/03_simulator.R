suppressMessages({ library(brms); library(posterior); library(dplyr)
  library(tidyr); library(ggplot2) })

## run_demo.R이 저장한 학생 자료(d_m1.rds)와 사후표본 풀(M4_draws_pool.rds: quick 4개, paper 2,000개)을 읽음
## 사후표본 풀은 적합 결과에서 무작위로 뽑은 부분집합이므로 그대로 사후표본으로 쓸 수 있음
d1 <- readRDS("d_m1.rds")
DR <- readRDS("M4_draws_pool.rds")
fit <- NULL

N   <- nrow(d1)
CIRC <- c("lY3HINC","PEDU")                          # 배경(circumstance) 집합 — fast_sim(bg_scale) 세대 간 재척도 대상
R2_WITH_REG <- TRUE
XC   <- cbind(1, as.matrix(d1[CIRC]))                # R² 지표용 설계행렬 (학생 자료의 값으로 고정)
if(R2_WITH_REG) XC <- cbind(XC, model.matrix(~ factor(Y3REG), d1)[, -1, drop = FALSE])
BOTQ <- d1$lY3HINC <= quantile(d1$lY3HINC, .20)      # 하위 20% 출신 (고정)
INC_FAMILY <- if("nu_lY12SINC" %in% names(DR)) "student" else "skew_normal"
## 모의한 로그 소득을 exp로 되돌리면 극단값 때문에 평균·지니가 지나치게 커지므로 [0, 자료의 취업자 최댓값]으로 자름(잘린 비율은 INC_CLIP에 셈)
INC_LOG_MAX <- max(d1$lY12SINC[d1$Y12EMP == 1], na.rm = TRUE)
INC_CLIP <- new.env(); INC_CLIP$n <- 0; INC_CLIP$hi <- 0; INC_CLIP$lo <- 0
TUT_HURDLE <- any(grepl("^b_TUT6_", names(DR)))
INC_HURDLE <- any(grepl("^b_SINC12_", names(DR)))
if(!TUT_HURDLE) cat("TUT6 계수가 없어 사교육비에 로그 정규 모형과 0 하한을 적용합니다.\n")
EXCL_NOCSAT <- nzchar(Sys.getenv("M4_EXCL_NOCSAT"))
KEEP <- rep(TRUE, N)
if(EXCL_NOCSAT){
  if(!"NOCSAT_EST" %in% names(d1)) stop("d_m1.rds에 NOCSAT_EST가 없음")
  KEEP <- is.na(d1$NOCSAT_EST) | d1$NOCSAT_EST != 1
  dir.create("sens_nocsat", showWarnings = FALSE); setwd("sens_nocsat")
  cat("미응시 추정자 제외 민감도: 지표 표본", sum(KEEP), "/", N, "| 산출 폴더 = sens_nocsat/\n") }
## 현상유지 기준값 (원단위): 학생 자료에서 계산하며 정책수단 격자의 기준값으로 사용
OBS <- c(priv = mean(d1$Y4PRIV), voc = mean(d1$HSTYPE == "voc"), spe = mean(d1$HSTYPE == "spec"),
         sd_hsbar = sd(tapply(d1$ACH3, d1$Y4SCHID, mean)),
         tut_mean = mean(expm1(d1$lY6TUTOR)))
cat("관측 기준값:\n"); print(round(OBS, 3))

# =====================================================================
# (0-a) 정책수단 정의: 원단위 5수준 격자 (기준값 = 학생 자료의 현상유지 값)
# =====================================================================
LEVERS <- list(
  phi  = list(stage=1, lab="고교수준 학생성취 평준화 정도", unit="φ (고교평균 중3성취 격차 (1−φ)배)",
              grid=c(-1, -.5, 0, .5, 1), base=0),
  voc  = list(stage=1, lab="직업계 비율",          unit="비율",
              grid=sort(unique(c(.05, .10, OBS[["voc"]], .25, .30))), base=OBS[["voc"]]),
  spe  = list(stage=1, lab="특목·자사 비율",       unit="비율",
              grid=sort(unique(c(.01, OBS[["spe"]], .05, .075, .10))), base=OBS[["spe"]]),
  tut  = list(stage=2, lab="고3 사교육비 배수",    unit="배수 k (원 금액 × k)",
              grid=c(.8, .85, .9, .95, 1), base=1))
LEV  <- names(LEVERS)
BASEV <- sapply(LEVERS, `[[`, "base")
LEV_LAB <- sapply(LEVERS, `[[`, "lab")
## 수단별 격자의 양 끝 값
LEV_LO <- sapply(LEVERS, function(l) min(l$grid)); LEV_HI <- sapply(LEVERS, function(l) max(l$grid))
## 격자 끝값끼리의 조합(예: φ −1 + 특목·자사고 10%)은 자료의 현상유지에서 멀리 떨어지므로 결과 해석에 주의(양수성 한계)
ACT_GRID_RL <- lapply(LEVERS, `[[`, "grid")                                       # phi −1…1 | voc .05….30 | spe .01….10 | tut .8…1 (각 5수준)
stopifnot(all(lengths(ACT_GRID_RL) == 5), all(mapply(function(g, b) any(abs(g - b) < 1e-9), ACT_GRID_RL, BASEV)))   # 수준 5개, 현상유지 값 포함
GRID_TAB <- bind_rows(lapply(names(ACT_GRID_RL), function(e) data.frame(lever = e, label = LEVERS[[e]]$lab, level = 1:5,
  value_RL = ACT_GRID_RL[[e]], observed = LEVERS[[e]]$base, wide_lo = min(LEVERS[[e]]$grid), wide_hi = max(LEVERS[[e]]$grid))))

# =====================================================================
# (0-b) 공용 헬퍼
# =====================================================================
hdi_lo <- function(x) unname(HDInterval::hdi(x, .95)["lower"]); hdi_hi <- function(x) unname(HDInterval::hdi(x, .95)["upper"])
gini <- function(x){ x <- sort(x[is.finite(x) & x > 0]); n <- length(x)
  if(n < 2) return(NA_real_); sum((2*seq_len(n) - n - 1) * x) / (n * sum(x)) }
rcat <- function(P, labs){ u <- runif(nrow(P)); cs <- t(apply(P, 1, cumsum))
  labs[max.col(u < cs, ties.method = "first")] }
gmean <- function(x, g) ave(x, g, FUN = mean)
r2_circ <- function(z, X = XC){                       # 배경집합 회귀 R²
  ok <- is.finite(z); z <- z[ok]; X <- X[ok, , drop = FALSE]
  f <- qr.fitted(qr(X), z); 1 - sum((z - f)^2) / sum((z - mean(z))^2) }

## [priv] 이항 확률: 절편 이동 s로 평균 확률 = target
shift_bin_to <- function(p, target){
  if(is.na(target) || abs(mean(p) - target) < 1e-6) return(p)
  s <- uniroot(function(s) mean(plogis(qlogis(p) + s)) - target, c(-15, 15))$root
  plogis(qlogis(p) + s) }
## [voc·spe] 다항 확률: col의 질량을 from 열과 교환하여 평균 = target
##   직업계고·특목의 효용에 δ_v, δ_s를 곱하고 소프트맥스로 다시 정규화: p′ = (p_g, δ_v p_v, δ_s p_s) / D. 두 비율의 평균이 목표가 되도록
##   log δ_v, log δ_s를 번갈아 1차원 근으로 풀어(교대 반복) 동시에 맞춘다. 상한·"일반고에서만 빼기" 규약이 필요 없다.
RETARGET_MODE <- Sys.getenv("M4_RETARGET", "odds"); stopifnot(RETARGET_MODE %in% c("odds", "prob"))
retarget_odds <- function(P, targets, tol = 1e-7, maxit = 50){                   # targets = c(voc = v*, spec = s*)
  la <- c(voc = 0, spec = 0)
  shift <- function(la){ W <- P; W[, "voc"] <- W[, "voc"] * exp(la[["voc"]]); W[, "spec"] <- W[, "spec"] * exp(la[["spec"]]); W / rowSums(W) }
  for(it in seq_len(maxit)){
    for(col in c("voc", "spec")){ tg <- targets[[col]]; if(is.na(tg)) next
      f <- function(x){ l2 <- la; l2[[col]] <- x; mean(shift(l2)[, col]) - tg }
      la[[col]] <- if(f(-20) > 0) -20 else if(f(20) < 0) 20 else uniroot(f, c(-20, 20), tol = 1e-10)$root }
    Pn <- shift(la); ok <- sapply(c("voc", "spec"), function(col) is.na(targets[[col]]) || abs(mean(Pn[, col]) - targets[[col]]) < tol)
    if(all(ok)) break }
  Pn }
retarget_prob <- function(P, col, from, target){
  cur <- mean(P[, col]); if(is.na(target) || abs(cur - target) < 1e-6) return(P)
  add_of <- function(cc){ a <- P[, col] * (cc - 1); pmax(pmin(a, P[, from]), -P[, col]) }
  f <- function(cc) mean(P[, col] + add_of(cc)) - target
  if(target <= 0) cc <- 0 else if(f(200) < 0) cc <- 200 else cc <- uniroot(f, c(0, 200))$root
  a <- add_of(cc); P[, col] <- P[, col] + a; P[, from] <- P[, from] - a; P }

# =====================================================================
# (0-c) 사후표본 한 행에서 계수를 꺼내 정책환경을 만듦
#   as_draws_df(fit)의 한 행 = 12개 방정식의 계수 + 무선절편 + 척도모수의 한 실현값
#   build_env(s)는 그 행을 방정식별 벡터로 정리하고, eta()가 학생 자료의 설계행렬과 곱해
#   brms의 posterior_linpred와 같은 선형예측자를 재현함
#   verify_env()는 적합 객체(fit)가 있을 때만 posterior_linpred와 대조함. 이 예제는 fit을 읽지 않으므로
#   건너뛰고, 05_qlearning.R의 무선절편 확인(random_intercept_check.csv)으로 대조함
# =====================================================================
.getv <- function(row, cands, label){
  for(p in cands){ nm <- grep(paste0("^", p), names(DR), value = TRUE)
    if(length(nm)){ v <- as.numeric(row[nm]); names(v) <- sub(paste0("^", p), "", nm); return(v) } }
  stop("계수를 찾지 못함: ", label) }
.getre <- function(row, cands, label){
  for(p in cands){ nm <- grep(paste0("^", p, "\\["), names(DR), value = TRUE)
    if(length(nm)){ v <- as.numeric(row[nm]); names(v) <- sub("^.*\\[(.+),Intercept\\]$", "\\1", nm); return(v) } }
  stop("무선효과를 찾지 못함: ", label) }
build_env <- function(s){
  row <- DR[s, ]
  list(
    b = list(ACH3 = .getv(row, "b_ACH3_", "ACH3"),
             hvoc = .getv(row, c("b_muvoc_HSTYPE_","b_HSTYPE_muvoc_"), "HSTYPE voc"),
             hspec= .getv(row, c("b_muspec_HSTYPE_","b_HSTYPE_muspec_"), "HSTYPE spec"),
             Y4PRIV = .getv(row, "b_Y4PRIV_", "Y4PRIV"),
             lY6HINC = .getv(row, "b_lY6HINC_", "lY6HINC"),
             lY6TUTOR= if(!TUT_HURDLE) .getv(row, "b_lY6TUTOR_", "lY6TUTOR"),
             tut_mu  = if(TUT_HURDLE) .getv(row, "b_TUT6_", "TUT6 mu"), tut_hu = if(TUT_HURDLE) .getv(row, "b_hu_TUT6_", "TUT6 hu"),
             CSAT = .getv(row, "b_CSAT_", "CSAT"),
             ujc  = .getv(row, c("b_mujc_UNIV3_","b_UNIV3_mujc_"), "UNIV3 jc"),
             uy4  = .getv(row, c("b_muy4_UNIV3_","b_UNIV3_muy4_"), "UNIV3 y4"),
             Y7UCAP = .getv(row, "b_Y7UCAP_", "Y7UCAP"), Y7UPRIV = .getv(row, "b_Y7UPRIV_", "Y7UPRIV"),
             Y7UMNEM = .getv(row, "b_Y7UMNEM_", "Y7UMNEM"),
             Y12EMP = .getv(row, "b_Y12EMP_", "Y12EMP"),
             lY12SINC = if(!INC_HURDLE) .getv(row, "b_lY12SINC_", "lY12SINC"),
             inc_mu = if(INC_HURDLE) .getv(row, "b_SINC12_", "SINC12 mu"), inc_hu = if(INC_HURDLE) .getv(row, "b_hu_SINC12_", "SINC12 hu")),
    re = list(ACH3 = .getre(row, "r_Y3SCHID__ACH3", "RE ACH3"),
              hvoc = .getre(row, c("r_Y3SCHID__muvoc_HSTYPE","r_Y3SCHID__HSTYPE_muvoc"), "RE voc"),
              hspec= .getre(row, c("r_Y3SCHID__muspec_HSTYPE","r_Y3SCHID__HSTYPE_muspec"), "RE spec"),
              Y4PRIV = .getre(row, "r_Y3SCHID__Y4PRIV", "RE Y4PRIV"),
              lY6TUTOR = if(!TUT_HURDLE) .getre(row, "r_Y4SCHID__lY6TUTOR", "RE lY6TUTOR"),
              tut_mu = if(TUT_HURDLE) .getre(row, "r_Y4SCHID__TUT6", "RE TUT6 mu"),
              tut_hu = if(TUT_HURDLE) .getre(row, "r_Y4SCHID__hu_TUT6", "RE TUT6 hu"),
              CSAT = .getre(row, "r_Y4SCHID__CSAT", "RE CSAT"),
              ujc  = .getre(row, c("r_Y4SCHID__mujc_UNIV3","r_Y4SCHID__UNIV3_mujc"), "RE jc"),
              uy4  = .getre(row, c("r_Y4SCHID__muy4_UNIV3","r_Y4SCHID__UNIV3_muy4"), "RE y4"),
              Y7UCAP = .getre(row, "r_Y4SCHID__Y7UCAP", "RE Y7UCAP"),
              Y7UPRIV = .getre(row, "r_Y4SCHID__Y7UPRIV", "RE Y7UPRIV"),
              Y7UMNEM = .getre(row, "r_Y4SCHID__Y7UMNEM", "RE Y7UMNEM")),
    sigma = c(ACH3 = row$sigma_ACH3, lY6HINC = row$sigma_lY6HINC,
              lY6TUTOR = if(TUT_HURDLE) row$sigma_TUT6 else row$sigma_lY6TUTOR,
              CSAT = row$sigma_CSAT, lY12SINC = if(INC_HURDLE) row$sigma_SINC12 else row$sigma_lY12SINC),
    alpha = if(!INC_HURDLE && INC_FAMILY == "skew_normal") row$alpha_lY12SINC else NA,
    nu    = if(INC_FAMILY == "student") row$nu_lY12SINC else NA)
}
eta <- function(b, d, re = NULL, gid = NULL){
  tn <- setdiff(names(b), "Intercept"); out <- rep(b[["Intercept"]], nrow(d))
  if(length(tn)) out <- out + as.numeric(as.matrix(d[tn]) %*% b[tn])
  if(!is.null(re)){ rv <- re[as.character(d[[gid]])]; if (anyNA(rv)) stop("School random intercept unavailable: ", gid); out <- out + unname(rv) }
  out }
r_inc <- function(env, mu){
  if(INC_FAMILY == "student") mu + env$sigma["lY12SINC"] * rt(length(mu), df = env$nu)
  else brms::rskew_normal(length(mu), mu, env$sigma["lY12SINC"], alpha = env$alpha) }

# =====================================================================
# (0-d) 전방 시뮬레이터 (3단계) — theta는 원단위 목표값 (이름 = LEV)
# =====================================================================
theta_base <- function() BASEV
sim_stage1 <- function(env, d, th){                    # 고입 관문: phi, priv, voc, spe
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
  d$HVOC <- as.integer(d$HSTYPE == "voc"); d$HSPE <- as.integer(d$HSTYPE == "spec")
  p <- plogis(eta(env$b$Y4PRIV, d, env$re$Y4PRIV, "Y3SCHID"))
  d$Y4PRIV <- rbinom(N, 1, p)
  d }
sim_stage2 <- function(env, d, th){                    # 시변 공변량 + 수능: tut
  d$lY6HINC  <- eta(env$b$lY6HINC, d) + rnorm(N, 0, env$sigma["lY6HINC"])
  if(TUT_HURDLE){
    hu  <- plogis(eta(env$b$tut_hu, d, env$re$tut_hu, "Y4SCHID"))
    amt <- ifelse(runif(N) < hu, 0, exp(eta(env$b$tut_mu, d, env$re$tut_mu, "Y4SCHID") + rnorm(N, 0, env$sigma["lY6TUTOR"])))
    if(th[["tut"]] != 1) amt <- th[["tut"]] * amt     # MTP q(A) = k·A (0원은 0원 유지)
    d$lY6TUTOR <- log1p(amt)
  } else {
    d$lY6TUTOR <- pmax(0, eta(env$b$lY6TUTOR, d, env$re$lY6TUTOR, "Y4SCHID") + rnorm(N, 0, env$sigma["lY6TUTOR"]))
    if(th[["tut"]] != 1) d$lY6TUTOR <- log1p(th[["tut"]] * expm1(d$lY6TUTOR)) }
  d$CSAT     <- eta(env$b$CSAT, d, env$re$CSAT, "Y4SCHID") + rnorm(N, 0, env$sigma["CSAT"])
  d$CSAT_bar <- gmean(d$CSAT, d$Y4SCHID); d$CSAT_wc <- d$CSAT - d$CSAT_bar
  d }
sim_stage3 <- function(env, d, th){
  ej <- exp(eta(env$b$ujc, d, env$re$ujc, "Y4SCHID")); ey <- exp(eta(env$b$uy4, d, env$re$uy4, "Y4SCHID"))
  P  <- cbind(none = 1, jc = ej, y4 = ey); P <- P / rowSums(P)
  d$UNIV3 <- factor(rcat(P, c("none","jc","y4")), levels = c("none","jc","y4"))
  d$UJC <- as.integer(d$UNIV3 == "jc"); d$U4Y <- as.integer(d$UNIV3 == "y4"); d$Y7UNI <- as.integer(d$UNIV3 != "none")
  for(v in c("Y7UCAP","Y7UPRIV","Y7UMNEM")){
    p <- plogis(eta(env$b[[v]], d, env$re[[v]], "Y4SCHID"))
    d[[v]] <- ifelse(d$Y7UNI == 1, rbinom(N, 1, p), 0); d[[paste0(v, "0")]] <- d[[v]] }
  d$Y12EMP <- rbinom(N, 1, plogis(eta(env$b$Y12EMP, d)))
  if(INC_HURDLE){
    hu <- plogis(eta(env$b$inc_hu, d)); amt <- ifelse(runif(N) < hu, 0, exp(eta(env$b$inc_mu, d) + rnorm(N, 0, env$sigma["lY12SINC"])))
    d$lY12SINC <- ifelse(d$Y12EMP == 1, log1p(amt), NA)
  } else d$lY12SINC <- ifelse(d$Y12EMP == 1, r_inc(env, eta(env$b$lY12SINC, d)), NA)
  li <- d$lY12SINC; ok <- !is.na(li)
  INC_CLIP$n <- INC_CLIP$n + sum(ok); INC_CLIP$hi <- INC_CLIP$hi + sum(li[ok] > INC_LOG_MAX); INC_CLIP$lo <- INC_CLIP$lo + sum(li[ok] < 0)
  d$lY12SINC[ok] <- pmin(INC_LOG_MAX, pmax(0, li[ok]))
  d }
fast_sim <- function(env, d, theta = theta_base(), seeds = NULL, bg_scale = 1){
  ## seeds = c(s1, s2, s3): 단계별 공통난수 (CRN) — 정책 간 비교 시 동일 시드 사용
  if(bg_scale != 1) for(v in CIRC) d[[v]] <- mean(d[[v]]) + bg_scale * (d[[v]] - mean(d[[v]]))
  if(!is.null(seeds)){ rs <- if(exists(".Random.seed", envir = .GlobalEnv)) get(".Random.seed", envir = .GlobalEnv) else NULL
                       on.exit(if(!is.null(rs)) assign(".Random.seed", rs, envir = .GlobalEnv), add = TRUE) }
  if(!is.null(seeds)) set.seed(seeds[1]); d <- sim_stage1(env, d, theta)
  if(!is.null(seeds)) set.seed(seeds[2]); d <- sim_stage2(env, d, theta)
  if(!is.null(seeds)) set.seed(seeds[3]); sim_stage3(env, d, theta) }

# =====================================================================
# (0-e) 지표: 수월성 3 + 형평성 3 (결과변수 CSAT·소득)
# =====================================================================
mdiff <- function(x){ x <- sort(x[is.finite(x)]); n <- length(x)
  if(n < 2) return(NA_real_); 2 * sum((2*seq_len(n) - n - 1) * x) / (n * (n - 1)) }
##   상위3 = 97분위 / 상위3평균 = 상위 3% 평균 / 하위20 = 현상유지 세계 수능 하위 20% '고정 집단'의 평균
metrics <- function(d, thr){
  y  <- (100 + 20 * d$CSAT)[KEEP]
  m1 <- c(평균 = mean(y), 중위값 = median(y),
          상위3 = quantile(y, .97, names = FALSE), 상위3평균 = mean(y[y >= quantile(y, .97, names = FALSE)]),
          상위3고정 = mean(y[thr$TOP3]), 하위20 = mean(y[thr$LOW20]),
          R2 = r2_circ(y, XC[KEEP, , drop = FALSE]), 지니 = gini(y), MD = mdiff(y), 진입률 = mean(y[BOTQ[KEEP]] >= thr$CSAT))
  emp <- which(d$Y12EMP == 1 & KEEP); yi <- exp(d$lY12SINC[emp]); bq <- BOTQ[emp]
  m2 <- c(평균 = mean(yi), 중위값 = median(yi),
          상위3 = quantile(yi, .97, names = FALSE), 상위3평균 = mean(yi[yi >= quantile(yi, .97, names = FALSE)]),
          상위3고정 = mean(yi[yi >= quantile(yi, .97, names = FALSE)]), 하위20 = quantile(yi, .20, names = FALSE),
          R2 = r2_circ(log(yi), XC[emp, , drop = FALSE]), 지니 = gini(yi), MD = mdiff(yi),
          진입률 = mean(yi[bq] >= thr$INC))
  list(CSAT = m1, INC = m2) }
MET <- c("평균","중위값","상위3","상위3평균","상위3고정","하위20","R2","지니","MD","진입률")   # 계산·저장되는 전체 지표
## "상위3고정"(현상유지 세계의 상위 3% 학생을 따라가는 평균)은 논문 부록의 비교용 지표로 계산만 하고 시나리오에는 쓰지 않음
IND <- list(EXC = c(EXC1 = "평균", EXC2 = "상위3평균", EXC3 = "하위20"),
            EQU = c(EQU1 = "지니", EQU2 = "R2", EQU3 = "진입률"))
EXC <- unname(IND$EXC); EQU <- unname(IND$EQU)
EQU_SIGN <- c(지니 = -1, R2 = -1, MD = -1, 진입률 = +1)                       # 형평성 개선 방향
SCEN_DEF <- expand.grid(eq_code = names(IND$EQU), exc_code = names(IND$EXC), stringsAsFactors = FALSE)[, 2:1]
SCEN_DEF$S       <- sprintf("S%d", seq_len(nrow(SCEN_DEF)))
SCEN_DEF$exc     <- unname(IND$EXC[SCEN_DEF$exc_code]); SCEN_DEF$eq <- unname(IND$EQU[SCEN_DEF$eq_code])
SCEN_DEF$eq_sign <- unname(EQU_SIGN[SCEN_DEF$eq])
SCEN_DEF$lab     <- sprintf("%s %s×%s (%s × %s)", SCEN_DEF$S, SCEN_DEF$exc_code, SCEN_DEF$eq_code, SCEN_DEF$exc, SCEN_DEF$eq)
thr_of <- function(d0){ y0 <- (100 + 20*d0$CSAT)[KEEP]
  list(CSAT  = quantile(y0, .80, names = FALSE),
       INC   = quantile(exp(d0$lY12SINC[d0$Y12EMP == 1 & KEEP]), .80, names = FALSE),
       LOW20 = which(y0 <= quantile(y0, .20, names = FALSE)),
       TOP3  = which(y0 >= quantile(y0, .97, names = FALSE))) }

## 모의 결과의 원단위 요약 (학교유형 비율, 고교 평균 성취의 표준편차 등)
nat_state <- function(d) c(
  P_priv = mean(d$Y4PRIV), P_voc = mean(d$HSTYPE == "voc"), P_spec = mean(d$HSTYPE == "spec"),
  sd_hsbar = sd(tapply(d$ACH3, d$Y4SCHID, mean)),
  tut_mean = mean(expm1(d$lY6TUTOR)), P_none = mean(d$UNIV3 == "none"),
  P_y4_enr = mean(d$UNIV3[d$UNIV3 != "none"] == "y4"))

# =====================================================================
# (0-f) 검증: 선형예측자 대조 + 학교유형 비율이 목표값에 도달하는지 점검 (fit이 있을 때만)
# =====================================================================
verify_env <- function(s_test = 777){
  if(is.null(fit)) return(invisible(TRUE))
  env <- build_env(s_test); cat("=== 선형예측자 검증 (draw", s_test, ") ===\n")
  chk <- list(ACH3 = c("ACH3","Y3SCHID"), lY6HINC = c("lY6HINC", NA),
              CSAT = c("CSAT","Y4SCHID"), Y4PRIV = c("Y4PRIV","Y3SCHID"), Y7UCAP = c("Y7UCAP","Y4SCHID"),
              Y12EMP = c("Y12EMP", NA))
  if(!INC_HURDLE) chk$lY12SINC <- c("lY12SINC", NA)
  if(!TUT_HURDLE) chk$lY6TUTOR <- c("lY6TUTOR", "Y4SCHID")
  nd <- d1; nd$SUB_UNI <- TRUE; nd$SUB_EMP <- TRUE; ok <- TRUE
  for(r in names(chk)){
    gid <- chk[[r]][2]
    e1 <- eta(env$b[[r]], d1, if(!is.na(gid)) env$re[[r]] else NULL, if(!is.na(gid)) gid else NULL)
    e2 <- as.numeric(posterior_linpred(fit, newdata = nd, resp = r, draw_ids = s_test, allow_new_levels = TRUE))
    dd <- max(abs(e1 - e2)); cat(sprintf("  %-9s max|diff| = %.2e %s\n", r, dd, ifelse(dd < 1e-6, "통과", "실패!")))
    if(dd >= 1e-6) ok <- FALSE }
  hchk <- list()
  if(TUT_HURDLE) hchk <- c(hchk, list(c("TUT6", "mu", "tut_mu", "Y4SCHID"), c("TUT6", "hu", "tut_hu", "Y4SCHID")))
  if(INC_HURDLE) hchk <- c(hchk, list(c("SINC12", "mu", "inc_mu", NA), c("SINC12", "hu", "inc_hu", NA)))
  for(h in hchk){
    e1 <- eta(env$b[[h[3]]], d1, if(!is.na(h[4])) env$re[[h[3]]] else NULL, if(!is.na(h[4])) h[4] else NULL)
    e2 <- as.numeric(posterior_linpred(fit, newdata = nd, resp = h[1], dpar = h[2], draw_ids = s_test, allow_new_levels = TRUE))
    dd <- max(abs(e1 - e2)); cat(sprintf("  %-9s max|diff| = %.2e %s\n", paste(h[1], h[2]), dd, ifelse(dd < 1e-6, "통과", "실패!")))
    if(dd >= 1e-6) ok <- FALSE }
  th <- theta_base(); th[c("voc","spe")] <- c(.30, .10)
  set.seed(1); dS <- fast_sim(env, d1, th); st <- nat_state(dS)
  cat(sprintf("  목표 도달: voc %.3f(→.30) spe %.3f(→.10)\n", st["P_voc"], st["P_spec"]))
  if(!ok) stop("검증 실패 — 계수/열 이름 매칭을 점검하세요"); invisible(TRUE) }

# =====================================================================
