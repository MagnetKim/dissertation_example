# =====================================================================
# 경로모형의 방정식별 설명변수와 수준 분해를 한 곳에 정의함 (논문에서는 결측 민감도 분석도 이 명세를 함께 사용)
#  수준: ACH3_wc·ACH3_bar = 중학교(Y3SCHID) 기준, ACH3_hswc·ACH3_hsbar·CSAT_bar·CSAT_wc = 고교(Y4SCHID) 기준
#       수능의 무선절편이 고교(Y4SCHID)이므로 중3 성취도 고교 기준으로 나누고, 중학교 평균을 함께 둔다.
# =====================================================================
REG_ADULT <- "Y6REG"
C1  <- "MALE + lY3HINC + PEDU + Y3REG + Y3PRIV + lY3TUTOR"          # 중3 시점 (식 1–3)
C6  <- "MALE + lY6HINC + PEDU + Y6REG"                               # 고3 시점 (식 5–10의 배경)
C12 <- paste0("MALE + lY6HINC + PEDU + ", REG_ADULT)                 # 성인기(12차) 식 11·12
RHS_HS3   <- paste0("ACH3_bar + ACH3_wc + ", C1)                                                   # 식 2·3 (+ (1|Y3SCHID))
RHS_CSAT  <- paste0("ACH3_hswc + ACH3_hsbar + ACH3_bar + HVOC + HSPE + Y4PRIV + ", C6, " + lY6TUTOR")  # 식 6 (+ (1|Y4SCHID))
RHS_UNI   <- paste0("CSAT_bar + CSAT_wc + HVOC + HSPE + Y4PRIV + ", C6, " + lY6TUTOR")             # 식 7–10 (+ (1|Y4SCHID))
RHS_ADULT <- paste0("CSAT + UJC + U4Y + Y7UCAP0 + Y7UPRIV0 + Y7UMNEM0 + HVOC + HSPE + Y4PRIV + ", C12, " + lY6TUTOR")  # 식 11·12 (군집 없음)
