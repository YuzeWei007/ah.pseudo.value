#====================================================
# Function: cox1: Cox Regression Models (Current version)
#====================================================

##=================================
## I: time          (nx1)
##    status        (nx1) 1=event, 0=censor (for calucation of IPCW, 1 should be censor)
##    covariates    (nxp) covariates
##    tau           (1x1) for IPCW 
##=================================
## O: nelson(t)	    (tx1) Lambda_C(t) <--Nelson-Alan
##    breslow(t)    (tx1) 
##    distinct	    (tx1) t <------------Unique time point in the dataset
##    Mi(t)         (nxt) Martingale
##    eta_beta_i  	(nxp) iid term for beta hat
##    eta_lam_i 	(nxt) iid term for Lambda hat
##    ipcw      	(nx1) ipcw
###################################
cox1<-function(time, status, covariates, tau=NULL){

  #-- number of covaraites --#
  ncov = ncol(as.matrix(covariates)); ncov

  #-- fit Cox and get beta --#
  tmpD=data.frame(cbind(time, status, covariates))
  vars = colnames(tmpD)[c(-1,-2)]
  fmla = as.formula(paste("Surv(time, status)~", paste(vars, collapse="+")))
  ft=coxph(fmla, data=tmpD)
  summary(ft)$coef
  beta = summary(ft)$coef[,1]
  # Lam.cox = basehaz(ft,centered=FALSE)

  if(ncov==1){ 
    bz = as.vector(unlist(covariates)) * rep(beta,length(time))
  }else{
    bz = covariates%*%beta
  }    
    ebz = exp(bz)
  # cbind(covariates%*%beta, predict(ft, type="lp"), (covariates-vtm(apply(covariates, 2, mean),nrow(covariates)))%*%beta)
  
  #-- initial --#
  if (is.null(tau)) tau = max(time)
  # distinct<-unique(sort(c(0, Lam.cox$time)))
  distinct<-unique(sort(c(0, time, tau)))
  t<-length(distinct)
  n<-length(time)
#  ncov = ncol(covariates)
  
  #-- n x t matrix
  wk1 = vtm(distinct,n);dim(wk1)
  wk2 = t(vtm(time, t))
  dNi = as.matrix(wk2==wk1 & t(vtm(status, t))==1)
  Ni = t(sapply(data.frame(t(dNi)), cumsum))
  #  dNi
  #  Ni
  Yi = as.matrix(wk2>=wk1)*1
  Ybar = apply(Yi, 2, sum)
  dNbar = apply(dNi, 2, sum)

  #--- S0bar, S1bar, S2bar ---
  Yiebz = Yi*t(vtm(ebz,t))      #--- n x t
  S0bar = apply(Yiebz, 2, mean) #--- t x 1

#=============================
 if(ncov!=1){

  wk1=data.frame(covariates)
  #sapply(wk1, range)
  tmp1 = function(x){apply(Yiebz*t(vtm(x,t)), 2, mean)}
  S1bar = t(sapply(wk1, tmp1)) #--- ncov x t

  wk2=data.frame(t(covariates))
  tmp2 = function(x){as.vector(x%*%t(x))}
  wk3 = data.frame(t(sapply(wk2, tmp2)))
  S2bar = t(sapply(wk3, tmp1)) #--- (ncov*ncov) x t
  dim(S2bar)
  
  S2bar.per.S0bar = S2bar/vtm(S0bar,ncov*ncov)
  S1bar.per.S0bar = S1bar/vtm(S0bar,ncov)
  wk4 = data.frame(S1bar.per.S0bar)
  S1bar.per.S0bar.2  = sapply(wk4, tmp2) #--- (ncov*ncov) x t
  dim(S1bar.per.S0bar.2)
  v_beta_t = S2bar.per.S0bar - S1bar.per.S0bar.2
  wk5=data.frame(t(v_beta_t))
  tmp5 = function(x){apply(vtm(x,n) * dNi, 1, sum)}
  wk6=sapply(wk5, tmp5)
  Ibeta1 = matrix(apply(wk6, 2, mean), nrow=ncov, ncol=ncov)
  InvIbeta1 = solve(Ibeta1)
  InvIbeta1 
}
#=============================
 if(ncov==1){
  S1bar = apply(Yiebz * t(vtm(as.matrix(covariates),t)), 2, mean) #--- ncov x t
  S2bar = apply(Yiebz * t(vtm(as.matrix(covariates) * as.matrix(covariates),t)), 2, mean) #--- (ncov*ncov) x t
  
  S2bar.per.S0bar = S2bar/S0bar
  S1bar.per.S0bar = S1bar/S0bar
  S1bar.per.S0bar.2  = S1bar.per.S0bar * S1bar.per.S0bar #--- (ncov*ncov) x t
  v_beta_t = S2bar.per.S0bar - S1bar.per.S0bar.2  # t x 1
  Ibeta1 = mean(dNi %*% v_beta_t) 
  InvIbeta1 = 1/Ibeta1
  InvIbeta1 
 }
#=============================


     
  #--- Bleslow Estimator (t x 1)
  breslow = cumsum(apply(dNi/vtm(S0bar,n),2,mean))
  #cbind(breslow, distinct, c(0,Lam.cox$hazard)) #--- check OK
  
  #--- Martingale --- (n x t)
  dAi = Yiebz * vtm(diff(c(0,breslow)),n)
   Ai = cumsum(apply(dAi, 2, mean))
   Mi = Ni - Ai
  dMi = dNi - dAi     

  #--- Lambda hat (sum of iid terms)
  wk1 = data.frame(t(vtm(1/S0bar,n)*dMi))
  wk2 = sapply(wk1, cumsum)
  eta_lam_i = t(wk2)




#=============================
 if(ncov!=1){
  #--- Information matrix
  wk7 = v_beta_t * vtm(S0bar, ncov*ncov) * vtm(diff(c(0,breslow)),ncov*ncov)
  Ibeta = matrix(apply(wk7, 1, sum), nrow=ncov, ncol=ncov)
  InvIbeta = solve(Ibeta)
  InvIbeta
  #--- check with coxph (ok) 
  # ft$var*n
  
  tmp2=c()
  for (i in 1:ncov){
    tmp1=apply((t(vtm(covariates[,i],t)) -  vtm(S1bar.per.S0bar[i,],n)) * dMi,1,sum)
    tmp2=rbind(tmp2,tmp1)
  }
  #--- beta hat (sum of iid terms)
  #-- 2026-11-26 fix: sign. The influence function of beta-hat is
  #   +Ibeta^{-1} * sum_t (Z_i - S1/S0) dM_i(t) (it now agrees with n*dfbeta from coxph).
  eta_beta_i = t(solve(Ibeta)%*%tmp2)
}
#=============================
 if(ncov==1){
  #--- Information matrix
  wk7 = v_beta_t * S0bar * diff(c(0,breslow))
  Ibeta = sum(wk7)
  InvIbeta = 1/Ibeta
  InvIbeta
  #--- check with coxph 
  # ft$var*n
  
  tmp1=apply((t(vtm(as.matrix(covariates),t)) -  vtm(S1bar.per.S0bar,n)) * dMi,1,sum)
  #--- beta hat (sum of iid terms)
  #-- 2026-11-26 fix: sign (see the multi-covariate case above)
  eta_beta_i = 1/(Ibeta)*tmp1
 }
#=============================



  
  #----------------------------------#
  # IPCW part # -- status 0 is event #
  #----------------------------------#
  event = 1-status
  event[time>=tau]=2
  
  wk1 = vtm(distinct,n);dim(wk1)
  wk2 = t(vtm(pmin(time,tau), t))
  dNCi = as.matrix(wk2==wk1); dNCi[dNCi==TRUE]=1
  wk3 = vtm(breslow,n)
  Lam0 = apply(wk3*dNCi,1,max)

  #-- 2026-11-26 fix: int_0^{t_i} Ebar(u) dLam0(u) with Ebar = S1bar/S0bar and t_i = min(time_i,tau).
  #   Needed for the derivative of the IPCW with respect to the Cox coefficient,
  #   because the Breslow estimator itself depends on the estimated coefficient.
  dLam0 = diff(c(0,breslow))
  Ebar = matrix(S1bar.per.S0bar, nrow=ncov)        #--- ncov x t
  Ebar[, S0bar==0] = 0
  cumEbar = t(apply(Ebar * vtm(dLam0, ncov), 1, cumsum))  #--- ncov x t
  intEbar = dNCi %*% t(cumEbar)                    #--- n x ncov
  Ghat = exp(-Lam0*ebz)
  ipcw = rep(0, n)
  ipcw = 1/Ghat
  ipcw[event==0]=0
  ipcw
 
 #----------------------------------------------------------
 # output
 #----------------------------------------------------------
 Z=list()
 Z$fit = ft					      #--- coxph object
 Z$distinct = distinct  	#--- Time points
 Z$breslow = breslow    	#--- Breslow Estimator
 Z$ebz = ebz            	#--- exp(ebz)   
 Z$InvIbeta = InvIbeta1 	#--- variance of n^{1/2}(hat{beta}-{beta})
 Z$ipcw = ipcw    		    # IPCW
 Z$Lam0.ebz = Lam0*ebz    # - log(1/ipcw)
 Z$Lam0 = Lam0            # Lambda0 at min(time,tau)             (added 2026-11-26)
 Z$intEbar = intEbar      # int_0^{min(time,tau)} Ebar dLambda0  (added 2026-11-26)
 Z$ebz = ebz              # exp(b'z)
 Z$eta_lam_i = eta_lam_i	# sum of iid terms for n^{1/2}(hat{Lambda}-{Lambda})   
 Z$eta_beta_i =eta_beta_i	# sum of iid terms for n^{1/2}(hat{beta}-{beta})
 
 class(Z)="cox1"
 return(Z)
}

 #----------------------------------------------------------
 # Example
 #----------------------------------------------------------
 if(0){
  vtm<-function(vc, dm){matrix(vc, ncol=length(vc), nrow=dm, byrow=T)}

  library(survRM2)
  D=rmst2.sample.data()
  D=D[1:312,]
  head(D)
  time=D$time
  status=D$status

  #--- multiple covariates  (OK)
  covariates=as.matrix(D[,c(3,4,6)])
  tau=7
  ft=cox1(time, status, covariates, tau=tau)
  ft$fit #-- coxph
  ft$fit$var #-- from coxph
  ft$InvIbeta/length(time) #--- ours
  
  #--- single covariate (OK)
  covariates=data.frame(as.matrix(D[,c(3)]))
  tau=7
  ft=cox1(time, status, covariates, tau=tau)
  ft$fit #-- from coxph
  sqrt(ft$InvIbeta/length(time)) #-- ours
 }

