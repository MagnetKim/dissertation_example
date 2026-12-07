zfun <- function(x) as.numeric(scale(x))
BIN  <- c("MALE","Y3PRIV","Y4PRIV","Y7UCAP","Y7UPRIV","Y7UMNEM","Y12EMP")
CIRC <- c("lY3HINC","PEDU")

##      수준 분해: 중3 성취 ACH3 → 중학교(Y3SCHID) 평균 ACH3_bar + 중학교 안 개인 ACH3_wc (식 2·3),
##                 고교(Y4SCHID) 평균 ACH3_hsbar + 고교 안 개인 ACH3_hswc (식 6, 수능)
##                 수능 CSAT → 고교(Y4SCHID) 평균 CSAT_bar + 고교 안 개인 CSAT_wc
build_frame_df <- function(dk){
  for(v in BIN) dk[[v]] <- as.integer(as.character(dk[[v]]))
  dk$HSTYPE <- factor(as.character(dk$HSTYPE), levels=c("gen","voc","spec"))
  dk$UNIV3  <- factor(as.character(dk$UNIV3),  levels=c("none","jc","y4"))

  ## UNIV3 더미 + 진학여부
  dk$UJC <- as.integer(dk$UNIV3=="jc"); dk$U4Y <- as.integer(dk$UNIV3=="y4")
  dk$Y7UNI <- as.integer(dk$UNIV3!="none")
  ## HSTYPE 더미
  dk$HGEN <- as.integer(dk$HSTYPE=="gen"); dk$HVOC <- as.integer(dk$HSTYPE=="voc")
  dk$HSPE <- as.integer(dk$HSTYPE=="spec")

  ## 군집ID 결측 제외
  dk <- dk %>% filter(!is.na(Y3SCHID), !is.na(Y4SCHID))

  ## 합성변수
  dk$TUT6 <- pmax(0, expm1(dk$lY6TUTOR))
  dk$ACH3u <- rowMeans(dk[c("Y3KOR","Y3ENG","Y3MAT")])
  dk$CSATu <- rowMeans(dk[c("Y6KOR","Y6MATH","Y6ENG")])
  dk$ACH3 <- zfun(rowMeans(cbind(zfun(dk$Y3KOR), zfun(dk$Y3ENG), zfun(dk$Y3MAT))))
  dk$CSAT <- zfun(rowMeans(cbind(zfun(dk$Y6KOR), zfun(dk$Y6MATH), zfun(dk$Y6ENG))))

  dk$SES <- zfun(rowMeans(cbind(zfun(dk$lY3HINC), zfun(dk$PEDU))))

  ## 수준분해
  dk <- dk %>% group_by(Y3SCHID) %>%
    mutate(ACH3_bar=mean(ACH3), ACH3_wc=ACH3-ACH3_bar) %>% ungroup() %>%
    group_by(Y4SCHID) %>%
    mutate(CSAT_bar=mean(CSAT), CSAT_wc=CSAT-CSAT_bar, ACH3_hsbar=mean(ACH3), ACH3_hswc=ACH3-ACH3_hsbar) %>% ungroup()

  ## 대학 군집 / 대학특성 조건부 0
  dk$UID2 <- ifelse(dk$Y7UNI==1 & !is.na(dk$Y7UID), paste0("U",dk$Y7UID), "U0")
  for(v in c("Y7UCAP","Y7UPRIV","Y7UMNEM"))
    dk[[paste0(v,"0")]] <- ifelse(dk$Y7UNI==1, dk[[v]], 0)

  dk$Y3SCHID <- factor(dk$Y3SCHID); dk$Y4SCHID <- factor(dk$Y4SCHID); dk$UID2 <- factor(dk$UID2)
  dk$SUB_UNI <- dk$Y7UNI == 1; dk$SUB_EMP <- dk$Y12EMP == 1
  as.data.frame(dk)
}
