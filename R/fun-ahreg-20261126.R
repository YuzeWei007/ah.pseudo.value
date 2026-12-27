#=====================================================================
#-- fun-ahreg.R (Current version) 
#=====================================================================

#---------------------------------
# Change from version 1
# - corresponding changes by updating kmcens2
# - clean up
#---------------------------------
# Change from version 2
# - making it handle covariate-specific censoring
# - include identity link (for difference)
#---------------------------------
# Change from version 3
# - add covariate-dependent censoring through Cox
#---------------------------------

#---------------------------------
# Child function: Vector to Matrix (same as VTM())
#---------------------------------
vtm<-function(vc, dm){matrix(vc, ncol=length(vc), nrow=dm, byrow=T)}
#---------------------------------

#=====================================================================
ahreg = function(time, 
                 status, 
                 covariates, 
                 tau=NULL, 
                 conf.int=0.95, 
                 strata=NULL, 
                 link="log",
                 covariates4cens=NULL){
#=====================================================================

  #=====================================================================
  # main function for inference of beta coefficients (depends survAH)
  #=====================================================================
  #  I: time              (n x 1)   
  #     status            (n x 1)      1=fail, 0=censor 
  #     covariates        (n x (p-1))  covariates (excluding intercept)
  #     tau               (1 x 1)      truncation time point
  #     conf.int          (1 x 1)      confidence coefficient (default 0.95) 
  #     strata            (n x 1)      variable to indicate strata 
  #     link              (char)       "log"(default) or "identity" 
  #     covariates4cens   (n x (q-1))  covariates for censoring 
  #  O: result            (p x 6)      Result (Est, SE, CI, Z, P)
  #     beta              (p x 1)      beta coefficient           
  #     Variance information (list)
  #       A 	       (p x p)      A(beta)        
  #       B 	       (p x p)      B(beta)        
  #       V 	       (p x p)      Variance-covariance matrix: A^{-1}BA^{-1}  
  #     Convergence Information (list)
  #       Criterion
  #       History of Newton-Raphson
  #     IPCW  information (list)
  #       kmcen object (if no covariates4cens) OR cox1 object 
  #  Functions to be used:
  #     1) kmcens2        To get ipcw and get iid form for KM for censoring
  #     2) cox1				    To get ipcw via Cox
  #     3) vtm            Vector to Matrix  
  #=====================================================================

  #-- initial --#
  if (is.null(tau)) print("Please specify tau")
  if (!is.null(strata) & !is.null(covariates4cens)){
  	print("Cannot specify both strata and covariates4cens")
  	stop
  }
  
  #--- check the number of covariates (no use)
  ncovariates = ncol(covariates)
  ncovariates  

  #--- check stratum ---
  if (is.null(strata)) {strata = rep(1, length(time)); unique_strata=1; nstrata=1}
  if (!is.null(strata)){
    unique_strata = sort(unique(strata))
    nstrata = length(unique_strata)
  }
  
  #---- initial value for beta -- 
  ah_rs = sum(status*as.numeric(time<tau))/sum(pmin(time, tau))
  b_ini = c(log(ah_rs), rep(0, ncol(covariates)))
  b_ini

  design_mat = cbind(rep(1,length(time)),covariates) 
  #-- when ncovariates is 1, this line will be needed
  if( is.null(colnames(design_mat))) colnames(design_mat)=paste0("X",1:ncol(design_mat)-1)
  if(!is.null(colnames(design_mat))) colnames(design_mat)[1]="Intercept"

  #========================================
  #-- IPCW --- (ref. t-year survivor)
  #========================================
  
  #------------------------------------------------------
  #------ independent or group-specific censoring -------
  #------------------------------------------------------
  if(is.null(covariates4cens)){
  wt=rep(0,length(time))
  psii_list=list()
  for (i in 1:nstrata){
     idx = strata == unique_strata[i]
     kmc<-kmcens2(time[idx], status[idx], tau=tau)
     wt[idx]=kmc$ipcw
     psii_list[[i]]=kmc$psii
  }
  }

  #------------------------------------------------------
  #------ Cox censoring ---------------------------------
  #------------------------------------------------------
  if(!is.null(covariates4cens)){
  	censoring = 1-status
  	# ignore censoring right on and after tau
  	censoring[time>=tau] = 0 
    fc.cox = cox1(time, censoring, covariates4cens, tau=tau)
    wt=fc.cox$ipcw
  }

  #========================================
  #-- Estimate beta (Newton-Raphson) --
  #========================================
  hx = c() ; ii=0 ; qq = 99999 ;
  beta=b_ini ; 
  max_itration = 20
  criterion = 1E-15
  convergence = 9
  if(link=="log"){
    while(ii < max_itration & qq > criterion){
      ii=ii+1
      gbeta=exp(design_mat %*% beta)   #-- gbeta --> g^{-1}(beat'Z) = exp(beta'Z)
      yy     = (as.numeric(time < tau) - gbeta*pmin(time, tau))*wt
      yy_mat = t(matrix(yy, ncol=length(yy), nrow=ncol(design_mat), byrow=T))
      S_beta = apply(design_mat * yy_mat,2,mean)
      zz     = gbeta*pmin(time, tau)*wt
      zz_mat = t(matrix(zz, ncol=length(zz), nrow=ncol(design_mat), byrow=T))
      A = - t(design_mat * zz_mat) %*% design_mat / nrow(design_mat)
      A_inv = solve(A)
      difference = A_inv %*% S_beta
      qq = sum(difference^2)
      hx = rbind(hx, c(ii, qq, beta))
      beta = beta - difference
      #print(qq)
      if (qq<=criterion) convergence = 0
    }
  }
  if(link=="identity"){
    while(ii < max_itration & qq > criterion){
      ii=ii+1
      gbeta  = design_mat %*% beta  #-- gbeta --> g^{-1}(beat'Z) = beta'Z
      yy     = (as.numeric(time < tau) - gbeta*pmin(time, tau))*wt
      yy_mat = t(matrix(yy, ncol=length(yy), nrow=ncol(design_mat), byrow=T))
      S_beta = apply(design_mat * yy_mat,2,mean)
      zz     = pmin(time, tau)*wt
      zz_mat = t(matrix(zz, ncol=length(zz), nrow=ncol(design_mat), byrow=T))
      A = - t(design_mat * zz_mat) %*% design_mat / nrow(design_mat)
      A_inv = solve(A)
      difference = A_inv %*% S_beta
      qq = sum(difference^2)
      hx = rbind(hx, c(ii, qq, beta))
      beta = beta - difference
      #print(qq)
      if (qq<=criterion) convergence = 0
    }
  }
  
  #-- save convergence info --
  convergence_information=list()
  convergence_information$convergence=0
  convergence_information$itration=ii
  convergence_information$qq=hx[,2]
  history=data.frame(hx)
  colnames(history)=c("Iteration","Q",paste0("beta",1:(ncol(hx)-2)))
  convergence_information$history=history

  #========================================
  #-- Asymptotic variance 
  #========================================
  if(link=="log"){
    gbeta   = exp(design_mat %*% beta)
    yy      = (as.numeric(time < tau) - gbeta*pmin(time, tau))*wt
    yy_mat  = t(vtm(yy, ncol(design_mat)))
    S_beta  = apply(design_mat * yy_mat,2,mean)
    zz      = gbeta*pmin(time, tau)*wt
  }
  if(link=="identity"){
    gbeta   = design_mat %*% beta
    yy      = (as.numeric(time < tau) - gbeta*pmin(time, tau))*wt
    yy_mat  = t(vtm(yy, ncol(design_mat)))
    S_beta  = apply(design_mat * yy_mat,2,mean)
    zz      = pmin(time, tau)*wt
  }
  zz_mat  = t(vtm(zz, ncol(design_mat)))
  A       = - t(design_mat * zz_mat) %*% design_mat / nrow(design_mat)


  #------------------------------------------------------
  #------ independent or group-specific censoring -------
  #------------------------------------------------------
  if(is.null(covariates4cens)){

  #-- K(beta,S) (2026-11-26 fix) --
  #   Influence of the Kaplan-Meier estimate of the censoring distribution:
  #     Ui = Z_i r_i w_i + (1/n_g) sum_{j in g} Z_j r_j w_j int_0^{t_j-} dM_i^C(u)/ybar_g(u),
  #   where g is the censoring stratum of subject i, M^C is the censoring martingale,
  #   ybar_g(u) = pr(X >= u) in stratum g, and t_j = min(time_j, tau).
  #   Changes from the previous version: the correction is added (it was subtracted),
  #   the factor 1/G(t_j) is included, and censoring at or after tau is not an event.
  term1   = design_mat*(as.numeric(yy)%*%t(rep(1,length(beta))))
  psii_ks = matrix(0, nrow=length(time), ncol=ncol(design_mat))
  for (i in 1:nstrata){
    idx = which(strata == unique_strata[i])
    tt  = time[idx]
    cc  = as.numeric(status[idx]==0 & tt < tau)
    uu  = sort(unique(tt[cc==1]))
    if(length(uu) > 0){
      atrisk = outer(tt, uu, ">=")*1                 #--- n_g x m
      ybar   = apply(atrisk, 2, mean)
      dNc    = outer(tt, uu, "==")*cc                #--- n_g x m
      dLam   = apply(dNc, 2, sum)/apply(atrisk, 2, sum)
      dMy    = (dNc - atrisk*vtm(dLam, length(idx)))/vtm(ybar, length(idx))
      if(length(uu)==1){
        cumA = matrix(dMy, ncol=1)
      }else{
        cumA = t(apply(dMy, 1, cumsum))              #--- n_g x m : int_0^{u_k} dM_i/ybar
      }
      kj     = findInterval(pmin(tt, tau), uu, left.open=TRUE)
      Acols  = cbind(0, cumA)[, kj+1, drop=FALSE]    #--- (i, j) : int_0^{t_j-} dM_i/ybar
      psii_ks[idx,] = Acols %*% term1[idx,,drop=FALSE] / length(idx)
    }
  }
  Ui      = term1 + psii_ks

  }

  #------------------------------------------------------
  #------ Cox censoring 
  #------------------------------------------------------
  if(!is.null(covariates4cens)){

    #--- First term --
    wk1a = (as.numeric(time < tau) - gbeta*pmin(time, tau))*wt
    term1 = t(vtm(wk1a,ncol(design_mat)))*design_mat
    #dim(term1)
    
    #--- Second term (2026-11-26 fix) --
    #    Coefficient of the influence function of gamma-hat (censoring Cox model):
    #      (1/n) sum_i Z_i r_i w_i exp(gamma'W_i) int_0^{t_i} {W_i - Ebar(u)} dLam0(u),
    #    with t_i = min(time_i, tau). The Ebar part accounts for the dependence of the
    #    Breslow estimator on gamma-hat. Without it the variance was not invariant to
    #    shifting a censoring covariate by a constant.
    wk2a = (as.numeric(time < tau) - gbeta*pmin(time, tau))*wt*fc.cox$ebz
    wk2b = t(vtm(wk2a,ncol(design_mat)))*design_mat
    Wc = as.matrix(covariates4cens)*as.numeric(fc.cox$Lam0) - fc.cox$intEbar
    K_gamma = t(wk2b) %*% Wc / length(time)
    term2 = t(K_gamma %*% t(fc.cox$eta_beta_i))

    #--- Third term (2026-11-26 fix) --
    #    Baseline cumulative hazard part:
    #      (1/n) sum_i Z_i r_i w_i exp(gamma'W_i) eta_lam(t_i),
    #    evaluated at t_i itself, with a positive sign. The previous construction
    #    (diff of an at-risk type sum) gave the opposite sign and shifted the
    #    evaluation point by one grid point.
    kidx = match(pmin(time, tau), fc.cox$distinct)
    term3 = fc.cox$eta_lam_i[, kidx, drop=FALSE] %*% wk2b / length(time)

    #--- sum of iid  --
    Ui      = term1 + term2 + term3
    dim(Ui)
 } 
 #===================================
 #== Results
 #===================================

  B       = (t(Ui) %*% Ui)/nrow(design_mat)
  V       = solve(A) %*% B %*% solve(A)
  se      = sqrt(diag(V)/nrow(design_mat))
  low     = beta - se*abs(qnorm((1-conf.int)/2))
  upp     = beta + se*abs(qnorm((1-conf.int)/2))
  zstat   = beta/se
  pval    = (1-pnorm(abs(zstat)))*2 #-- 2-sided

  result  = data.frame(cbind(beta, se, low, upp, zstat, pval))
  colnames(result)=c("Est","SE",paste0("low_",conf.int),paste0("upp_",conf.int),"Z","p")
  
  #-- save variance info --
  variance_information=list()
  variance_information$A = A
  variance_information$B = B
  variance_information$V = V
  variance_information$n = nrow(design_mat)
  variance_information$Ui = Ui   #-- iid contributions of the estimating function (added 2026-11-26)
  
  #===================================
  #======= output 
  #===================================
  Z=list()
  Z$result = result
  Z$beta = beta
  Z$beta.var = V/nrow(design_mat)
  Z$Ainv = solve(A)
  Z$B = B
  Z$predicted = gbeta
  Z$link=link
  if( is.null(covariates4cens)){
    Z$ipcw_information = kmc   
    Z$nstrata=nstrata
    }
  if(!is.null(covariates4cens)){
    Z$ipcw_information = fc.cox
    Z$nstrata=NA}
  Z$convergence_information = convergence_information
  Z$variance_information = variance_information
  class(Z)="ahreg"
  return(Z)
}
#=====================================================================
# Example 
#=========
if(0){

  #-- load required libraries
  library(survAH)
  source("fun-kmcens2.R")
  source("fun-cox1.R")
  
  #-- load sample data -- 
  library(survRM2)
  D=rmst2.sample.data()
  head(D)
  time=D$time
  status=D$status
  arm=D$arm
  covariates=as.matrix(D[,c(3)])
  covariates=as.matrix(D[,c(3,4,6)])
  covariates4cens=as.matrix(D[,c(4,6)]) #--- got a irregular weight 
  covariates4cens=as.matrix(D[,c(3,4)]) 
  conf.int=0.95
  strata=NULL
  link="log"
  tau=7
  
  #arm=D$arm
  #plot(survfit(Surv(time, status)~arm))
  #plot(survfit(Surv(time, 1-status)~arm))
  ft1=ahreg(time, status, covariates, tau=7)
  ft1$result
  ft2=ahreg(time, status, covariates, tau=7, strata=arm)
  ft2$result
  ft3=ahreg(time, status, covariates, tau=7, strata=arm, link="identity")
  ft3$result
  #-- compare with ah2 --
  ah2=ah2(time, status , arm, tau=tau)
  ah2$rah
  exp(ft1$result[2,c(1,3,4)])
  exp(ft2$result[2,c(1,3,4)])
  ft3$result
  ah2$dah

  #-- covariate dependent censoring via Cox 
  ft4=ahreg(time, status, covariates, tau=7, covariates4cens=covariates4cens)
  ft4$result
  ft1$result
  ft2$result
  
  ft2$Ainv
  ft4$Ainv
  ft2$B
  ft4$B

  ft5=ahreg(time, status, covariates, tau=7, covariates4cens=covariates)
  ft5$result
  
}


