#################################################################################
#################################################################################
#Super learner for time-to-event outcomes tutorial
#
#Helper functions for evaluating predicted 10-year risks in the test data (dta_test).
#These replace the calibration and evaluation code that was previously repeated in each method file.
#
#Requires: functions.R (Brier, ipa, c_index_ties, wCD_AUCt) and one of the censoring_weights_*.R
#files, which create dta_test$cens.wt and wt_matrix_eventsonly.
#################################################################################
#################################################################################

#---------------------------------
#Brier score, scaled Brier score (IPA), C-index and cumulative/dynamic AUC at 10 years
#C-index and AUC are returned as percentages.
#The AUC is evaluated at the last event time before 10 years, which equals the AUC at 10 years.
#---------------------------------

evaluate_risk <- function(risk.pred, method = "") {
  max.event.time <- max(dta_test$time[dta_test$status == 1])
  data.frame(
    method  = method,
    Brier   = Brier(time = dta_test$time, status = dta_test$status, risk = risk.pred,
                    seq.time = 10, weights = dta_test$cens.wt),
    IPA     = ipa(time = dta_test$time, status = dta_test$status, risk = risk.pred,
                  seq.time = 10, weights = dta_test$cens.wt),
    C_index = 100 * as.numeric(c_index_ties(time = dta_test$time, status = dta_test$status,
                                            risk = risk.pred, tau = 10,
                                            weightmatrix = wt_matrix_eventsonly)),
    AUC     = 100 * wCD_AUCt(time = dta_test$time, status = dta_test$status, risk = risk.pred,
                             seq.time = max.event.time, plot = FALSE,
                             weightmatrix = wt_matrix_eventsonly)$AUCt$AUC
  )
}

#---------------------------------
#Cross-check of the C-index and AUC using the survival and timeROC packages.
#These use Kaplan-Meier censoring weights, so they agree with evaluate_risk()
#only when censoring_weights_KM.R has been used.
#---------------------------------

evaluate_risk_check <- function(risk.pred) {
  c(C_index_concordance = concordance(Surv(dta_test$time, dta_test$status) ~ risk.pred,
                                      reverse = TRUE, timewt = "n/G2")$concordance,
    AUC_timeROC = timeROC::timeROC(T = dta_test$time, delta = dta_test$status, marker = risk.pred,
                                   cause = 1, weighting = "marginal", times = 10,
                                   iid = FALSE)$AUC[2])
}

#---------------------------------
#Calibration plot: individuals are grouped by tenths of predicted risk, and the mean
#predicted risk in each group is plotted against the Kaplan-Meier estimate of the
#10-year risk in that group.
#---------------------------------

calib_plot <- function(risk.pred, main = "") {
  cut_points <- c(0, quantile(risk.pred, probs = seq(0.1, 0.9, 0.1)), 1)
  risk_group <- cut(risk.pred, breaks = cut_points, include.lowest = TRUE, labels = FALSE)
  pred_grp <- sapply(1:10, function(g) mean(risk.pred[risk_group == g]))
  obs_grp <- sapply(1:10, function(g) {
    if (!any(risk_group == g)) return(NA)
    km <- survfit(Surv(time, status) ~ 1, data = dta_test[risk_group == g, ])
    1 - stepfun(km$time, c(1, km$surv))(10)
  })
  plot(pred_grp, obs_grp, type = "b", xlim = c(0, 1), ylim = c(0, 1),
       xlab = "Predicted risk", ylab = "Estimated actual risk", main = main)
  abline(0, 1, lty = 2)
}
