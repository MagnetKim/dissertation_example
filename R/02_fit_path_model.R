suppressPackageStartupMessages({library(brms); library(dplyr)})
source(file.path(scripts,"P0_build_common.R"))
source(file.path(scripts,"M2_spec.R"))
d1 <- build_frame_df(d)
M_FIT <- 1L
NB <- "normal(0, 1)"; NL <- "normal(0, 2)"
INC_ZERO <- "keep"; INC_FAMILY <- "student"
prkey <- function(p) paste(p$class, p$resp, p$dpar, sep="|")
filter_prior <- function(p, form, dat){
  gp <- get_prior(form, data = dat)
  ok <- prkey(p) %in% prkey(gp[gp$coef == "", ])
  if(any(!ok)) cat("※ 제외된 사전분포:", paste(prkey(p)[!ok], collapse=", "), "\n")
  p[ok, ]
}
F_ <- function(s) as.formula(s)


# =====================================================================
# 경로모형 방정식 12개 (중3 성취 → 고교유형·사립 → 고3 소득·사교육비 → 수능 → 대학 → 고용·소득)
# =====================================================================
bf_ach  <- bf(F_(paste0("ACH3 ~ ", C1, " + (1|Y3SCHID)")))                                              # 식 1
bf_hst  <- bf(F_(paste0("HSTYPE ~ ", RHS_HS3, " + (1|Y3SCHID)")), family = categorical())  # 식 2
bf_hpr  <- bf(F_(paste0("Y4PRIV ~ ", RHS_HS3, " + (1|Y3SCHID)")), family = bernoulli())    # 식 3
bf_csat <- bf(F_(paste0("CSAT ~ ", RHS_CSAT, " + (1|Y4SCHID)")))                                       # 식 6
bf_uni  <- bf(F_(paste0("UNIV3 ~ ", RHS_UNI, " + (1|Y4SCHID)")), family = categorical())                 # 식 7
subU <- function(y) bf(F_(paste0(y, " | subset(SUB_UNI) ~ ", RHS_UNI, " + (1|Y4SCHID)")), family = bernoulli())  # 식 8–10
bf_cap <- subU("Y7UCAP"); bf_upr <- subU("Y7UPRIV"); bf_nem <- subU("Y7UMNEM")
bf_emp  <- bf(F_(paste0("Y12EMP ~ ", RHS_ADULT)), family = bernoulli())                                 # 식 11
bf_inc <- bf(F_(paste0("lY12SINC | subset(SUB_EMP) ~ ", RHS_ADULT)), family = student())
bf_hinc6 <- bf(F_("lY6HINC ~ lY3HINC + PEDU + Y3REG"))                                                  # 식 4 (시변 소득 AR(1))
RHS_TUT <- paste0("lY3TUTOR + PEDU + lY6HINC + Y6REG + HVOC + HSPE + Y4PRIV + MALE + (1|Y4SCHID)")
bf_tut6 <- bf(F_(paste0("TUT6 ~ ", RHS_TUT)), F_(paste0("hu ~ ", RHS_TUT)), family = hurdle_lognormal())

full_f <- bf_ach + bf_hst + bf_hpr + bf_hinc6 + bf_tut6 + bf_csat + bf_uni +
  bf_cap + bf_upr + bf_nem + bf_emp + bf_inc + set_rescor(FALSE)
INC_RESP <- if(INC_ZERO == "hurdle") "SINC12" else "lY12SINC"

pri_A <- c(prior_string(NB, class="b", resp="ACH3"),
           prior_string(NB, class="b", resp="lY6HINC"),
           prior_string(NB, class="b", resp="TUT6"),
           prior_string(NL, class="b", resp="TUT6", dpar="hu"),
           prior_string(NB, class="b", resp="CSAT"),
           prior_string(NL, class="b", resp="HSTYPE", dpar="muvoc"),
           prior_string(NL, class="b", resp="HSTYPE", dpar="muspec"),
           prior_string(NL, class="b", resp="UNIV3",  dpar="mujc"),
           prior_string(NL, class="b", resp="UNIV3",  dpar="muy4"),
           prior_string(NL, class="b", resp="Y4PRIV"),
           prior_string(NL, class="b", resp="Y7UCAP"),
           prior_string(NL, class="b", resp="Y7UPRIV"),
           prior_string(NL, class="b", resp="Y7UMNEM"),
           prior_string(NL, class="b", resp="Y12EMP"),
           prior(exponential(2), class="sd", resp="ACH3"),
           prior(exponential(2), class="sd", resp="TUT6"),
           prior(exponential(2), class="sd", resp="TUT6", dpar="hu"),
           prior(exponential(2), class="sd", resp="Y4PRIV"),
           prior(exponential(2), class="sd", resp="CSAT"),
           prior(exponential(2), class="sd", resp="Y7UCAP"),
           prior(exponential(2), class="sd", resp="Y7UPRIV"),
           prior(exponential(2), class="sd", resp="Y7UMNEM"),
           prior(exponential(2), class="sd", resp="HSTYPE", dpar="muvoc"),
           prior(exponential(2), class="sd", resp="HSTYPE", dpar="muspec"),
           prior(exponential(2), class="sd", resp="UNIV3",  dpar="mujc"),
           prior(exponential(2), class="sd", resp="UNIV3",  dpar="muy4"))
pri_A <- c(pri_A, if(INC_ZERO == "hurdle") c(prior_string(NB, class="b", resp="SINC12"), prior_string(NL, class="b", resp="SINC12", dpar="hu"))
                  else prior_string(NB, class="b", resp="lY12SINC"))
pri_A <- filter_prior(pri_A, full_f, d1)

fit <- brm(full_f,data=d1,prior=pri_A,backend="rstan",seed=20260904,
           chains=if(quick) 1L else 4L, cores=if(quick) 1L else 4L,
           iter=if(quick) 160L else 3000L, warmup=if(quick) 100L else 1000L,
           refresh=0)
saveRDS(d1,"d_m1.rds")
