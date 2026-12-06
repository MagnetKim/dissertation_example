generate_students <- function() {
  set.seed(1101)
  n <- 1000L
  normal <- function(sd = 1) rnorm(n, 0, sd)
  mid <- sample(rep(1:50, each = 20))
  income <- 5.6 + rnorm(50, 0, .3)[mid] + normal(.65)
  edu <- 14 + 1.4 * (income - 5.6) + normal(1.6)
  ach <- .7 * (income - 5.6) + .18 * (edu - 14) + normal()
  # Sort noisy achievement into school catchments; each high school has 20 students.
  hs <- (rank(ach + normal(1.6)) - 1L) %/% 20L + 1L
  voc <- sample(1:n, 198, prob = exp(-.35 * ach))
  spec <- sample(setdiff(1:n, voc), 28, prob = exp(.5 * ach[setdiff(1:n, voc)]))
  kind <- rep("gen", n); kind[voc] <- "voc"; kind[spec] <- "spec"
  hi <- 1.4 + .75 * income + normal(.35)
  tut <- ifelse(runif(n) < plogis(-.65 - .4 * (income-5.6)), 0,
                exp(3 + .42*(income-5.6) + .15*ach + normal(.65)))
  score <- .52*ach + .25*ave(ach, hs) + .18*(income-5.6) + .07*log1p(tut) -
    .1*(kind=="voc") + .12*(kind=="spec") + rnorm(50,0,.15)[hs] + normal(.6)
  uni <- cut(score + normal(), c(-Inf,-.7,.15,Inf), labels=c("none","jc","y4"))
  emp <- rbinom(n,1,.73)
  d <- data.frame(SID=1:n,Y3SCHID=mid,Y4SCHID=hs,Y7UID=sample(1:35,n,TRUE),
    Y3REG=sample(1:4,50,TRUE)[mid], Y6REG=sample(1:4,50,TRUE)[hs],
    MALE=rbinom(n,1,.5), Y3PRIV=rbinom(50,1,.25)[mid], Y4PRIV=rbinom(50,1,.45)[hs],
    lY3HINC=income, PEDU=edu, lY3TUTOR=pmax(0,2+.4*ach+normal()),
    lY6HINC=hi,lY6TUTOR=log1p(tut),HSTYPE=factor(kind,levels=c("gen","voc","spec")),
    Y3KOR=500+35*ach+normal(13),Y3MAT=500+35*ach+normal(14),Y3ENG=500+35*ach+normal(15),
    Y6KOR=100+15*score+normal(6),Y6MATH=100+15*score+normal(7),Y6ENG=100+15*score+normal(6),
    UNIV3=uni,Y7UCAP=rbinom(n,1,plogis(-.5+.4*score)),Y7UPRIV=rbinom(n,1,.6),
    Y7UMNEM=rbinom(n,1,.35),Y12EMP=emp,lY12SINC=5.45+.12*score+normal(.3))
  attr(d,"info_vars") <- c("SID","Y3SCHID","Y4SCHID","Y7UID")
  d
}
