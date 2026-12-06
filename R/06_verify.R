reward_of <- function(out,b0,w,oc,exm,eqm,esg) {
  w*(out$m[[oc]][[exm]]-b0$m[[oc]][[exm]])/RNG[[oc]][[exm]] +
    (1-w)*esg*(out$m[[oc]][[eqm]]-b0$m[[oc]][[eqm]])/RNG[[oc]][[eqm]]
}
MET6 <- unname(c(IND$EXC,IND$EQU))
MET6_ASCII <- c("mean","top3","low20","gini","r2","entry")
scenarios <- c("S5","S6","S8","S9")

# Each row is a scenario. Columns are changes in the two outcomes (positive = better).
changes <- function(result, base) {
  d <- result$m$CSAT - base$m$CSAT
  cbind(excellence=unname(d[unlist(EXC_DEF[scenarios])]),
        equity=vapply(scenarios,function(s) unname(d[EQU_DEF[[s]]$m])*EQU_DEF[[s]]$sign,numeric(1)))
}
scores <- function(delta) {
  vapply(seq_along(scenarios),function(j) {
    s <- scenarios[j]
    .5*delta[j,1]/RNG$CSAT[[EXC_DEF[[s]]]] + .5*delta[j,2]/RNG$CSAT[[EQU_DEF[[s]]$m]]
  },numeric(1))
}
run_analysis <- function() {
  ensure_eval()
  stopifnot(NA_FULL==625L, all(lengths(ACT_GRID)==5L), !anyDuplicated(EVAL$ids),
            identical(EVAL$ids[seq_len(S_POOL)],IDS),T_STEP==10L)
  # Retain first-period changes for independent comparison against policy trajectories.
  delta <- array(0,c(625,N_EVAL,4,2))
  for (i in seq_len(N_EVAL)) {
    for (a in seq_len(NA_FULL)) {
      r <- run_step(EVAL$env[[i]], EVAL$thr[[i]], i, ACT[a, ])
      delta[a,i,,] <- changes(r,EVAL$b0[[i]])
    }
  }
  stopifnot(max(abs(delta[A_BASE,,,]))<1e-9)
  summary <- do.call(rbind,lapply(seq_along(scenarios),function(j){
    x <- delta[,,j,1]; y <- delta[,,j,2]
    data.frame(scenario=scenarios[j],action=1:NA_FULL,ACT,
               d_exc=rowMeans(x),d_equ=rowMeans(y),
               exc_lo=apply(x,1,quantile,.025),exc_hi=apply(x,1,quantile,.975),
               equ_lo=apply(y,1,quantile,.025),equ_hi=apply(y,1,quantile,.975),
               reward=.5*rowMeans(x)/RNG$CSAT[[EXC_DEF[[scenarios[j]]]]] +
                      .5*rowMeans(y)/RNG$CSAT[[EQU_DEF[[scenarios[j]]]$m]],
               p_both_strict=rowMeans(x>1e-9 & y>1e-9))
  }))
  write.csv(summary,file.path(outdir,"policy_comparison.csv"),row.names=FALSE)
  # Search fixed actions using only training environments. Evaluate transitions directly.
  totals <- matrix(0,625,4)
  widths <- apply(ACT,2,function(x) diff(range(x)))
  for (i in seq_len(S_POOL)) {
    for (a in seq_len(NA_FULL)) {
      bg <- 1
      for (t in seq_len(T_STEP)) {
        r <- run_step(ENVS[[i]],THR[[i]],i,ACT[a,],bg)
        cost <- if(t==1) .1*sum(abs(ACT[a,]-BASEV)/widths) else 0
        totals[a,] <- totals[a,]+GAMMA^(t-1)*(scores(changes(r,BASE0[[i]]))-cost)
        bg <- bg_of(r$gap,BASE0[[i]]$gap)
      }
    }
  }
  write.csv(data.frame(rep=seq_len(N_EVAL),pool_row=EVAL$ids,
    original_draw=DR$.draw[EVAL$ids],chain=DR$.chain[EVAL$ids],iteration=DR$.iteration[EVAL$ids],
    training=EVAL$ids %in% IDS),file.path(outdir,"draw_index.csv"),row.names=FALSE)
  curves <- trajectories <- benchmarks <- list()
  max_error <- 0
  for (j in seq_along(scenarios)) {
    SC <- scenarios[j]; CB <- "C11"; EPISODES_X <- if(quick) 60L else 40000L
    source(file.path(scripts,"05_qlearning.R"),local=environment())
    fitted <- train_fa()
    ev <- eval_fa(function(bg,t,zp) which.max(qvals2(fitted$W,fitted$v,chi_of(bg,t),zp)))
    fixed <- which.max(totals[,j])
    ref <- eval_fa(function(bg,t,zp) fixed)
    p <- ev$traj
    first <- p[p$t==1,]
    stopifnot(identical(as.integer(first$draw),as.integer(EVAL$ids)))
    idx <- cbind(first$a_full,first$rep)
    max_error <- max(max_error,abs(first$d_exc-delta[,,j,1][idx]),abs(first$d_eq-delta[,,j,2][idx]))
    trajectories[[j]] <- cbind(scenario=SC,p)
    curves[[j]] <- fitted$curve
    benchmarks[[j]] <- data.frame(scenario=SC,fixed_action=fixed,
      learned_return=mean(ev$rets_c),fixed_return=mean(ref$rets_c))
  }
  stopifnot(max_error < 1e-9)
  paths <- do.call(rbind,trajectories)
  write.csv(paths,file.path(outdir,"policy_trajectories.csv"),row.names=FALSE)
  write.csv(do.call(rbind,benchmarks),file.path(outdir,"benchmark.csv"),row.names=FALSE)
  settled <- aggregate(cbind(d_exc,d_eq)~scenario+rep,paths[paths$t>=6,],mean)
  settled$both <- with(settled,d_exc>1e-9 & d_eq>1e-9)
  write.csv(aggregate(cbind(d_exc,d_eq,both)~scenario,settled,mean),file.path(outdir,"settled_policy.csv"),row.names=FALSE)
  png(file.path(outdir,"learning_curve.png"),width=900,height=500)
  block <- if(quick) 5 else 500
  matplot(seq(block,EPISODES_X,by=block),sapply(curves,function(x) colMeans(matrix(x,block))),
          type="l",lty=1,xlab="Episode",ylab="Mean discounted training return")
  legend("topleft",scenarios,col=1:4,lty=1); dev.off()
  png(file.path(outdir,"policy_choices.png"),width=1100,height=700)
  par(mfrow=c(2,2))
  for (v in LEV) {
    trends <- tapply(paths[[v]],list(paths$t,paths$scenario),mean)
    matplot(1:10,trends,type="l",lty=1,xlab="Generation",ylab=v)
    legend("topright",colnames(trends),col=1:4,lty=1)
  }
  dev.off()
  writeLines(c(paste("profile",profile),paste("draws",N_EVAL,"training",S_POOL),
    "PASS original draw rows, action grid, status quo and draw IDs",
    sprintf("PASS maximum first-period g-computation vs learned policy difference %.12g",max_error)),
    file.path(outdir,"verification.txt"))
  writeLines(capture.output(sessionInfo()),file.path(outdir,"sessionInfo.txt"))
}
