library(tidyverse)
library(mgcv)
library(metafor)
library(MASS)
rm(list = ls());gc()
# 1. set different lag pattern -------------------------------------------------------------
ERF1 <- function(x){
  ((exp(-x)-exp(-13))/1000)/(exp(-0)-exp(-13))
}
#curve(ERF1,0,13)

ERF2 <- function(x){
  ((exp(-x/5)-exp(-13/5))/1000)/((exp(-0/5)-exp(-13/5)))
}
#curve(ERF2,0,13)

ERF3 <- function(x){
  ((exp(-x/10)-exp(-13/10))/1000)/((exp(-0/10)-exp(-13/10)))
}
#curve(ERF3,0,13)


# 2. simulation -----------------------------------------------------------

for (rho in c(0.3, 0.5, 0.7, 0.9)){
  maxit <-500
  outs <- vector("list",maxit)
  tables <- vector("list",maxit)
  simss <- vector("list", maxit)
  for (seed in 1:500){
    nday=3000
    set.seed(seed)
    ## 2.1 generate the data ----------------------------------------------------
    df_exp <- data.frame(date=1:nday,
                         x_1=as.vector(arima.sim(model = list(ar = rho), n = nday,sd=5))+30)
    
    txs <- array(NA,dim=c(nday,14,5))
    dimnames(txs) <- list(date=df_exp$date,
                          lag=0:13,
                          omit = c("nomiss","structure33.3","structure66.7","random33.3","random66.7"))
    for(lag in 0:13){
      txs[(lag+1):nday,lag+1,1] <- as.matrix(df_exp[1:(nday-lag),2])
    }
    
    ty<-array(NA,dim = c(nday,3))
    dimnames(ty)<-list(date=df_exp$date,
                       f = c("f_1","f_2","f_3"))
    
    ty[,"f_1"] <- exp(apply(txs[,,1],1,function(x) sum(x*ERF1(0:13))))*10*exp(rnorm(nday,0,0.01))
    ty[,"f_2"] <- exp(apply(txs[,,1],1,function(x) sum(x*ERF2(0:13))))*10*exp(rnorm(nday,0,0.01))
    ty[,"f_3"] <- exp(apply(txs[,,1],1,function(x) sum(x*ERF3(0:13))))*10*exp(rnorm(nday,0,0.01))
    
    tmp <- df_exp
    tmp[seq(1,nday,by=3),2] <- NA
    for(lag in 0:13){
      txs[(lag+1):nday,lag+1,2] <- as.matrix(tmp[1:(nday-lag),2])
    }
    tmp <- df_exp
    tmp[-seq(1,nday,by=3),2] <- NA
    for(lag in 0:13){
      txs[(lag+1):nday,lag+1,3] <- as.matrix(tmp[1:(nday-lag),2])
    }
    
    tmp <- df_exp
    tmp[sample(1:nday, round(nday/3)),2] <- NA
    for(lag in 0:13){
      txs[(lag+1):nday,lag+1,4] <- as.matrix(tmp[1:(nday-lag),2])
    }
    
    tmp <- df_exp
    tmp[-sample(1:nday, round(nday/3)),2] <- NA
    for(lag in 0:13){
      txs[(lag+1):nday,lag+1,5] <- as.matrix(tmp[1:(nday-lag),2])
    }
    
    # 2.2. estimate the vcov -----------------------------------------------------------
    library(geoR)
    df_exp$zero=0
    rhos=array(NA,dim=c(14,14,3,5))
    dimnames(rhos)<-list(rlag=1:14-1,
                         clag=1:14-1,
                         f=dimnames(ty)[[2]],
                         omit=dimnames(txs)[[3]])
    # when we need to estimate the correlation coefficient matrix
    lag=13
    for (omit in dimnames(txs)[[3]]){
      df_exp$x=txs[,lag+1,omit]
      vg<-variog(coords=df_exp[!is.na(df_exp$x),c("date","zero")],data=df_exp$x[!is.na(df_exp$x)],max.dist = 13*2)
      vgf<-variofit(vg,kappa = 0.5)
      #plot(vg,main=x);lines(vgf)
      vc<-varcov.spatial(coords=cbind(0:13,0),cov.model=vgf$cov.model,cov.pars = vgf$cov.pars,nugget=vgf$nugget,kappa=vgf$kappa)
      vc<-vc$varcov/vc$varcov[1,1]
      #image(vc,main=x)
      rhos[,,"f_1",omit]=vc
      rhos[,,"f_2",omit]=vc
      rhos[,,"f_3",omit]=vc
    }
    
    # when we know the exact correlation coefficient matrix
    # for (row in 1:14){
    #   for (col in 1:14) {
    #     for (omit in dimnames(txs)[[3]]){
    #       for (f in dimnames(ty)[[2]]){
    #         rhos[row,col,f,omit]=rho^abs(row-col)
    #       }
    #     }
    #   }
    # }
    # 2.3 fit model ------------------------------------------------------------
    df=4
    coefs<-array(NA,c(df,3,5))
    dimnames(coefs)<-list(bs=1:df,
                          f=dimnames(ty)[[2]],
                          omit=c("nomiss","structure33.3","structure66.7","random33.3","random66.7"))
    vcs<-array(NA,c(df,df,3,5))
    dimnames(vcs)<-list(r=1:df,
                        c=1:df,
                        f=dimnames(ty)[[2]],
                        omit=c("nomiss","structure33.3","structure66.7","random33.3","random66.7"))
    txs <- txs[14:nday,,]
    ty <- ty[14:nday,]
    df_exp <- df_exp[14:nday,]
    tab=NULL
    
    for(f in dimnames(ty)[[2]]){
      for (omit in dimnames(txs)[[3]]){
        beta <- data.frame(lag=0:13, coef=NA, var = NA)
        for(lag in 0:13){
          df_exp$x <- txs[,lag+1,omit]
          df_exp$y <- ty[,f]
          m<-lm(log(y)~x, data=df_exp)
          beta$coef[lag+1] <- coef(m)["x"]
          beta$var[lag+1] <- vcov(m)["x","x"]
        }
        beta$coef <- solve(rhos[,,f,omit])%*%beta$coef # correction of beta
        beta$var <- solve(rhos[,,f,omit])^2%*%beta$var
        m0 <- gam(coef~s(lag,k=df), data=beta)
        bs <- predict(m0, newdata = data.frame(lag=0:13),type="lpmatrix")
        m <- rma(yi=coef,
                 vi=var,
                 mods = ~ bs-1,
                 data = beta)
        coefs[,f,omit] <- coef(m)
        vcs[,,f,omit] <- vcov(m)
        tab<-rbind(tab,data.frame(f=f,omit=omit,AIC=AIC(m),BIC=BIC(m),LL=logLik(m)))
      }
    }
  
    sims=array(NA,dim=c(14,1000,3,5))
    dimnames(sims)=list(lag=1:14-1,
                        sim=1:1000,
                        f=dimnames(ty)[[2]],
                        omit=dimnames(txs)[[3]])
    for(f in dimnames(ty)[[2]]){
      for (omit in dimnames(txs)[[3]]){
        sim<-10*mvrnorm(1000,as.numeric(coefs[,f,omit]),vcs[,,f,omit])
        sim[1,]=10*coefs[,f,omit]
        sims[,,f,omit]<- bs%*%t(sim)
      }
    }
    # We also offer an alternative method using the varying-coefficient model.
    #The former focuses more on the smoothness of the lag effect, while the latter emphasizes the maximum utilization of the sample.
    # df=4
    # coefs<-array(NA,c(df,3,5))
    # dimnames(coefs)<-list(bs=1:df,
    #                       f=dimnames(ty)[[2]],
    #                       omit=c("nomiss","structure33.3","structure66.7","random33.3","random66.7"))
    # bss<-array(NA,c(14,df,3,5))
    # dimnames(bss)<-list(lag=0:13,
    #                     bs=1:df,
    #                     f=dimnames(ty)[[2]],
    #                     omit=c("nomiss","structure33.3","structure66.7","random33.3","random66.7"))
    # 
    # vcs<-array(NA,c(df,df,3,5))
    # dimnames(vcs)<-list(r=1:df,
    #                     c=1:df,
    #                     f=dimnames(ty)[[2]],
    #                     omit=c("nomiss","structure33.3","structure66.7","random33.3","random66.7"))
    # 
    # txs <- txs[14:nday,,]
    # ty <- ty[14:nday,]
    # df_exp <- df_exp[14:nday,]
    # tab=NULL
    # 
    # for(f in dimnames(ty)[[2]]){
    #   for (omit in dimnames(txs)[[3]]){
    #     lng=NULL
    #     for(lag in 0:13){
    #       df_exp$x <- txs[,lag+1,omit]
    #       df_exp$y <- ty[,f]
    #       df_exp$lag <- lag
    #       tmp <- df_exp
    #       lng <- rbind(lng,tmp)
    #     }
    #     m <- gam(log(y)~s(lag,by=x,k=df,sp=0)+as.factor(lag),data = lng)
    #     
    #     tmp=lng
    #     tmp$x[lng$date==lng$date[1]]=10
    #     tmp$x[is.na(tmp$x)]=10
    #     b<-gam(log(y)~s(lag,by=x,k=df,sp=0),data=tmp)
    #     bs<-model.matrix(b)[which(lng$date==lng$date[1]),-1]
    #     
    #     coef<-coef(m)[colnames(bs)]
    #     vc<-vcov(m)[colnames(bs),colnames(bs)]
    #     
    #     coefs[,f,omit]=coef
    #     vcs[,,f,omit]=vc
    #     bss[,,f,omit]=bs
    #     
    #     tab<-rbind(tab,data.frame(f=f,omit=omit,AIC=AIC(m),BIC=BIC(m),LL=logLik(m)))
    #   }
    # }
    # 
    # sims=array(NA,dim=c(14,1000,3,5))
    # dimnames(sims)=list(lag=1:14-1,
    #                     sim=1:1000,
    #                     f=dimnames(ty)[[2]],
    #                     omit=dimnames(txs)[[3]])
    # for(f in dimnames(ty)[[2]]){
    #   for (omit in dimnames(txs)[[3]]){
    #     sim<-mvrnorm(1000,as.numeric(coefs[,f,omit]),vcs[,,f,omit])
    #     sim[1,]=coefs[,f,omit]
    #     bs=bss[,,f,omit]
    #     ws=solve(rhos[,,f,omit])
    #     sims[,,f,omit]<- ws%*%bs%*%t(sim)
    #   }
    # }
    
    # 2.4 save simulation result -----------------------------------------------------------------
    out<-NULL
    for(f in dimnames(ty)[[2]]){
      for (omit in dimnames(txs)[[3]]){
        out<-rbind(out,data.frame(lag=1:14-1,OVB=sims[,1,f,omit],
                                  OVB.lo=apply(sims[,,f,omit],1,quantile,0.025),
                                  OVB.up=apply(sims[,,f,omit],1,quantile,1-0.025),
                                  f=f,omit=omit,True=NA))
      }
    }
    
    table<-NULL
    for(f in dimnames(ty)[[2]]){
      for (omit in dimnames(txs)[[3]]){
        table<-rbind(table,data.frame(cum=sum(sims[,1,f,omit]),
                                      cum.lo=quantile(apply(sims[,,f,omit],2,sum),0.025),
                                      cum.up=quantile(apply(sims[,,f,omit],2,sum),1-0.025),
                                      f=f,omit=omit,True=NA))
      }
    }
    
    outs[[seed]]<-out
    tables[[seed]]<-table
    simss[[seed]]<-sims
    print(seed)
  }
  save(outs,tables,simss, file = paste0("sim_result_rho=",rho,".RData"))
  print(rho)
}


# 3. plot and table -----------------------------------------------------------------

for (rho in c(0.3, 0.5, 0.7, 0.9)){
  load(paste0("sim_result_rho=",rho,".RData"))
  sims<-array(NA,dim = c(14,5000,3,5))
  dimnames(sims)=list(lag=1:14-1,
                      sim=1:5000,
                      f=c("f_1", "f_2", "f_3"),
                      omit=c("nomiss","structure33.3", "structure66.7", "random33.3","random66.7"))
  
  ## 3.1 plot data -----------------------------------------------------------
  
  for (i in 1:maxit){
    set.seed(i) 
    tmp <- simss[[i]]
    sims[,((i-1)*10+1):(i*10),,]<-tmp[,sample(1:1000,10),,]
  }
  out<-NULL
  for(f in dimnames(ty)[[2]]){
    for (omit in dimnames(txs)[[3]]){
      out<-rbind(out,data.frame(lag=1:14-1,OVB=apply(sims[,,f,omit],1,quantile,0.5),
                                OVB.lo=apply(sims[,,f,omit],1,quantile,0.025),
                                OVB.up=apply(sims[,,f,omit],1,quantile,1-0.025),
                                f=f,omit=omit,True=NA))
    }
  }
  tmp <-out
  for (omit in dimnames(txs)[[3]]){
    tmp <- rbind(tmp,data.frame(lag=1:14-1,OVB=NA,
                                OVB.lo=NA,
                                OVB.up=NA,
                                f="f_1",omit=omit,True=10*ERF1(0:13)))
  }
  for (omit in dimnames(txs)[[3]]){
    tmp <- rbind(tmp,data.frame(lag=1:14-1,OVB=NA,
                                OVB.lo=NA,
                                OVB.up=NA,
                                f="f_2",omit=omit,True=10*ERF2(0:13)))
  }
  for (omit in dimnames(txs)[[3]]){
    tmp <- rbind(tmp,data.frame(lag=1:14-1,OVB=NA,
                                OVB.lo=NA,
                                OVB.up=NA,
                                f="f_3",omit=omit,True=10*ERF3(0:13)))
  }
  
  p <- ggplot(data = tmp) +
    geom_ribbon(data = tmp[!is.na(tmp$OVB), ], 
                aes(x = lag, ymin = OVB.lo, ymax = OVB.up, fill = "95% CI of beta"), 
                alpha = 0.3) +
    geom_path(aes(x = lag, y = OVB, color = "OVB")) +
    geom_path(aes(x = lag, y = True, color = "True")) +
    facet_grid(f ~ omit, scales = "free") +
    geom_hline(aes(yintercept = 0), linetype = 2) +
    facet_grid(f ~ omit, 
               scales = "free",
               labeller = labeller(
                 f = c("f_1" = "DLF1", "f_2" = "DLF2","f_3" = "DLF3"), 
                 omit = c("nomiss" = "No missing", 
                          "structure33.3" = "Structure (33.3%)",
                          "random33.3" = "Random (33.3%)", 
                          "structure66.7" = "Structure (66.7%)",
                          "random66.7" = "Random (66.7%)")
               )) +
    labs(
      x = "Lag", 
      y = "Value of beta"
    ) +
    scale_color_manual(
      name = "Beta", 
      values = c("OVB" = "#ed2726", "True" = "#1d86c6"), 
      labels = c("OVB" = "Estimate value", "True" = "True value") 
    ) +
    scale_fill_manual(
      name = "",
      values = c("95% CI of beta" = "#ed2726")
    ) +
    theme(
      legend.position = "bottom", 
      strip.text = element_text(size = 8, face = "bold"),
      axis.title = element_text(size = 10, face = "bold"),
      legend.title = element_text(size = 8, face = "bold") 
    )
  pdf(paste0("lag_ovb_rho=",rho,".pdf"),height=6,width=6)
  print(p)
  dev.off()
  
   # 3.2 table ---------------------------------------------------------------
  table1 <- array(NA,dim=c(5000,3,5))
  dimnames(table1) <- list(sim=1:5000,
                           f=c("f_1","f_2","f_3"),
                           omit=dimnames(txs)[[3]])
  table2 <- array(NA,dim=c(500,3,5))
  dimnames(table2) <- list(sim=1:500,
                           f=c("f_1","f_2","f_3"),
                           omit=dimnames(txs)[[3]])
  for (i in 1:maxit){
    tmp <- tables[[i]][1:15,]
    tmp2 <- simss[[i]]
    for (omit in dimnames(txs)[[3]]){
      table2[i,,omit] <- (tmp$cum.lo[which(tmp$omit==omit)] < c(sum(10*ERF1(0:13)),sum(10*ERF2(0:13)),sum(10*ERF3(0:13))))&(tmp$cum.up[which(tmp$omit==omit)] > c(sum(10*ERF1(0:13)),sum(10*ERF2(0:13)),sum(10*ERF3(0:13))))
      for (f in c("f_1","f_2","f_3")){
        table1[((i-1)*10+1):(i*10),f,omit] <- apply(tmp2[,,f,omit],2,sum)[sample(1:1000,10)]
      }
    }
  }
  cum_med <- apply(table1,c(2,3),quantile,0.5)
  cum_lo <- apply(table1,c(2,3),quantile,0.025)
  cum_up <- apply(table1,c(2,3),quantile,0.975)
  cover <- apply(table2,c(2,3),sum)/5
  cum <- expand.grid(rownames(cum_med),colnames(cum_med))
  cum$true <- NA
  cum$true[which(cum$Var1 =="f_1")] <- round(sum(10*ERF1(0:13)),4)
  cum$true[which(cum$Var1 =="f_2")] <- round(sum(10*ERF2(0:13)),4)
  cum$true[which(cum$Var1 =="f_3")] <- round(sum(10*ERF3(0:13)),4)
  cum$val <- round(as.vector(cum_med),4)
  cum$lo <- round(as.vector(cum_lo),4)
  cum$up <- round(as.vector(cum_up),4)
  cum$ci <- paste(cum$lo,cum$up,sep = "-")
  cum$crate <- round(as.vector(cover),2)
  cum$bias <- round((cum$val/cum$true-1)*100,2)
  cum$rmse <- NA
  cum$rmse[which(cum$Var1 =="f_1")] <- apply(table1[,"f_1",], 2,function(x) sqrt(sum((x-sum(10*ERF1(0:13)))^2)/500))
  cum$rmse[which(cum$Var1 =="f_2")] <- apply(table1[,"f_2",], 2,function(x) sqrt(sum((x-sum(10*ERF2(0:13)))^2)/500))
  cum$rmse[which(cum$Var1 =="f_3")] <- apply(table1[,"f_3",], 2,function(x) sqrt(sum((x-sum(10*ERF3(0:13)))^2)/500))
  cum$rmse <- round(cum$rmse,4)
  cum<-cum[c(1:3,10:15,4:9),c(-5,-6)]
  write.csv(cum, file = paste0("table_rho=",rho,".csv"))
}

# 4. sensitive for rho=0.7 ------------------------------------------------
rho=0.7
maxit <-500
outs <- vector("list",maxit)
tables <- vector("list",maxit)
simss <- vector("list", maxit)
for (seed in 1:500){
  nday=3000
  set.seed(seed)
  df_exp <- data.frame(date=1:nday,
                       x_1=as.vector(arima.sim(model = list(ar = rho), n = nday,sd=5))+30)
  
  txs <- array(NA,dim=c(nday,14,5))
  dimnames(txs) <- list(date=df_exp$date,
                        lag=0:13,
                        omit = c("nomiss","structure75","structure86","random75","random86"))
  for(lag in 0:13){
    txs[(lag+1):nday,lag+1,1] <- as.matrix(df_exp[1:(nday-lag),2])
  }
  
  ty<-array(NA,dim = c(nday,3))
  dimnames(ty)<-list(date=df_exp$date,
                     f = c("f_1","f_2","f_3"))
  
  ty[,"f_1"] <- exp(apply(txs[,,1],1,function(x) sum(x*ERF1(0:13))))*10*exp(rnorm(nday,0,0.01))
  ty[,"f_2"] <- exp(apply(txs[,,1],1,function(x) sum(x*ERF2(0:13))))*10*exp(rnorm(nday,0,0.01))
  ty[,"f_3"] <- exp(apply(txs[,,1],1,function(x) sum(x*ERF3(0:13))))*10*exp(rnorm(nday,0,0.01))
  
  tmp <- df_exp
  tmp[-seq(1,nday,by=4),2] <- NA
  for(lag in 0:13){
    txs[(lag+1):nday,lag+1,2] <- as.matrix(tmp[1:(nday-lag),2])
  }
  tmp <- df_exp
  tmp[-seq(1,nday,by=7),2] <- NA
  for(lag in 0:13){
    txs[(lag+1):nday,lag+1,3] <- as.matrix(tmp[1:(nday-lag),2])
  }
  
  tmp <- df_exp
  tmp[-sample(1:nday, round(nday/4)),2] <- NA
  for(lag in 0:13){
    txs[(lag+1):nday,lag+1,4] <- as.matrix(tmp[1:(nday-lag),2])
  }
  
  tmp <- df_exp
  tmp[-sample(1:nday, round(nday/7)),2] <- NA
  for(lag in 0:13){
    txs[(lag+1):nday,lag+1,5] <- as.matrix(tmp[1:(nday-lag),2])
  }
  
  library(geoR)
  df_exp$zero=0
  rhos=array(NA,dim=c(14,14,3,5))
  dimnames(rhos)<-list(rlag=1:14-1,
                       clag=1:14-1,
                       f=dimnames(ty)[[2]],
                       omit=dimnames(txs)[[3]])
  # when we need to estimate the correlation coefficient matrix
  lag=14
  for (omit in dimnames(txs)[[3]]){
    df_exp$x=txs[,lag,omit]
    vg<-variog(coords=df_exp[!is.na(df_exp$x),c("date","zero")],data=df_exp$x[!is.na(df_exp$x)],max.dist = 13*2)
    vgf<-variofit(vg,kappa = 0.4)
    #plot(vg,main=x);lines(vgf)
    vc<-varcov.spatial(coords=cbind(0:13,0),cov.model=vgf$cov.model,cov.pars = vgf$cov.pars,nugget=vgf$nugget,kappa=vgf$kappa)
    vc<-vc$varcov/vc$varcov[1,1]
    #image(vc,main=x)
    rhos[,,"f_1",omit]=vc
    rhos[,,"f_2",omit]=vc
    rhos[,,"f_3",omit]=vc
  }
  
  # when we know the exact correlation coefficient matrix
  # for (row in 1:14){
  #   for (col in 1:14) {
  #     for (omit in dimnames(txs)[[3]]){
  #       for (f in dimnames(ty)[[2]]){
  #         rhos[row,col,f,omit]=rho^abs(row-col)
  #       }
  #     }
  #   }
  # }

  df=4
  coefs<-array(NA,c(df,3,5))
  dimnames(coefs)<-list(bs=1:df,
                        f=dimnames(ty)[[2]],
                        omit=dimnames(txs)[[3]])
  vcs<-array(NA,c(df,df,3,5))
  dimnames(vcs)<-list(r=1:df,
                      c=1:df,
                      f=dimnames(ty)[[2]],
                      omit=dimnames(txs)[[3]])
  txs <- txs[14:nday,,]
  ty <- ty[14:nday,]
  df_exp <- df_exp[14:nday,]
  tab=NULL
  
  for(f in dimnames(ty)[[2]]){
    for (omit in dimnames(txs)[[3]]){
      beta <- data.frame(lag=0:13, coef=NA, var = NA)
      for(lag in 0:13){
        df_exp$x <- txs[,lag+1,omit]
        df_exp$y <- ty[,f]
        m<-lm(log(y)~x, data=df_exp)
        beta$coef[lag+1] <- coef(m)["x"]
        beta$var[lag+1] <- vcov(m)["x","x"]
      }
      beta$coef <- solve(rhos[,,f,omit])%*%beta$coef # correction of beta
      beta$var <- solve(rhos[,,f,omit])^2%*%beta$var
      m0 <- gam(coef~s(lag,k=df), data=beta)
      bs <- predict(m0, newdata = data.frame(lag=0:13),type="lpmatrix")
      m <- rma(yi=coef,
               vi=var,
               mods = ~ bs-1,
               data = beta)
      coefs[,f,omit] <- coef(m)
      vcs[,,f,omit] <- vcov(m)
      tab<-rbind(tab,data.frame(f=f,omit=omit,AIC=AIC(m),BIC=BIC(m),LL=logLik(m)))
    }
  }
  
  sims=array(NA,dim=c(14,1000,3,5))
  dimnames(sims)=list(lag=1:14-1,
                      sim=1:1000,
                      f=dimnames(ty)[[2]],
                      omit=dimnames(txs)[[3]])
  for(f in dimnames(ty)[[2]]){
    for (omit in dimnames(txs)[[3]]){
      sim<-10*mvrnorm(1000,as.numeric(coefs[,f,omit]),vcs[,,f,omit])
      sim[1,]=10*coefs[,f,omit]
      sims[,,f,omit]<- bs%*%t(sim)
    }
  }
  
  out<-NULL
  for(f in dimnames(ty)[[2]]){
    for (omit in dimnames(txs)[[3]]){
      out<-rbind(out,data.frame(lag=1:14-1,OVB=sims[,1,f,omit],
                                OVB.lo=apply(sims[,,f,omit],1,quantile,0.025),
                                OVB.up=apply(sims[,,f,omit],1,quantile,1-0.025),
                                f=f,omit=omit,True=NA))
    }
  }
  
  table<-NULL
  for(f in dimnames(ty)[[2]]){
    for (omit in dimnames(txs)[[3]]){
      table<-rbind(table,data.frame(cum=sum(sims[,1,f,omit]),
                                    cum.lo=quantile(apply(sims[,,f,omit],2,sum),0.025),
                                    cum.up=quantile(apply(sims[,,f,omit],2,sum),1-0.025),
                                    f=f,omit=omit,True=NA))
    }
  }
  
  outs[[seed]]<-out
  tables[[seed]]<-table
  simss[[seed]]<-sims
  print(seed)
}
save(outs,tables,simss, file = paste0("sim_result_sensitive_rho=",rho,".RData"))

load(paste0("sim_result_sensitive_rho=",rho,".RData"))
sims<-array(NA,dim = c(14,5000,3,5))
dimnames(sims)=list(lag=1:14-1,
                    sim=1:5000,
                    f=c("f_1", "f_2", "f_3"),
                    dimnames(txs)[[3]])

for (i in 1:maxit){
  set.seed(i) 
  tmp <- simss[[i]]
  sims[,((i-1)*10+1):(i*10),,]<-tmp[,sample(1:1000,10),,]
}
out<-NULL
for(f in dimnames(ty)[[2]]){
  for (omit in dimnames(txs)[[3]]){
    out<-rbind(out,data.frame(lag=1:14-1,OVB=apply(sims[,,f,omit],1,quantile,0.5),
                              OVB.lo=apply(sims[,,f,omit],1,quantile,0.025),
                              OVB.up=apply(sims[,,f,omit],1,quantile,1-0.025),
                              f=f,omit=omit,True=NA))
  }
}
tmp <-out
for (omit in dimnames(txs)[[3]]){
  tmp <- rbind(tmp,data.frame(lag=1:14-1,OVB=NA,
                              OVB.lo=NA,
                              OVB.up=NA,
                              f="f_1",omit=omit,True=10*ERF1(0:13)))
}
for (omit in dimnames(txs)[[3]]){
  tmp <- rbind(tmp,data.frame(lag=1:14-1,OVB=NA,
                              OVB.lo=NA,
                              OVB.up=NA,
                              f="f_2",omit=omit,True=10*ERF2(0:13)))
}
for (omit in dimnames(txs)[[3]]){
  tmp <- rbind(tmp,data.frame(lag=1:14-1,OVB=NA,
                              OVB.lo=NA,
                              OVB.up=NA,
                              f="f_3",omit=omit,True=10*ERF3(0:13)))
}

p <- ggplot(data = tmp) +
  geom_ribbon(data = tmp[!is.na(tmp$OVB), ], 
              aes(x = lag, ymin = OVB.lo, ymax = OVB.up, fill = "95% CI of beta"), 
              alpha = 0.3) +
  geom_path(aes(x = lag, y = OVB, color = "OVB")) +
  geom_path(aes(x = lag, y = True, color = "True")) +
  facet_grid(f ~ omit, scales = "free") +
  geom_hline(aes(yintercept = 0), linetype = 2) +
  facet_grid(f ~ omit, 
             scales = "free",
             labeller = labeller(
               f = c("f_1" = "DLF1", "f_2" = "DLF2","f_3" = "DLF3"), 
               omit = c("nomiss" = "No missing", 
                        "structure75" = "Structure (75%)",
                        "random75" = "Random (75%)", 
                        "structure86" = "Structure (85.7%)",
                        "random86" = "Random (85.7%)")
             )) +
  labs(
    x = "Lag", 
    y = "Value of beta"
  ) +
  scale_color_manual(
    name = "Beta", 
    values = c("OVB" = "#ed2726", "True" = "#1d86c6"), 
    labels = c("OVB" = "Estimate value", "True" = "True value") 
  ) +
  scale_fill_manual(
    name = "",
    values = c("95% CI of beta" = "#ed2726")
  ) +
  theme(
    legend.position = "bottom", 
    strip.text = element_text(size = 8, face = "bold"),
    axis.title = element_text(size = 10, face = "bold"),
    legend.title = element_text(size = 8, face = "bold") 
  )

pdf(paste0("lag_ovb_sensitive_rho=",rho,".pdf"),height=6,width=6)
print(p)
dev.off()

table1 <- array(NA,dim=c(5000,3,5))
dimnames(table1) <- list(sim=1:5000,
                         f=c("f_1","f_2","f_3"),
                         omit=dimnames(txs)[[3]])
table2 <- array(NA,dim=c(500,3,5))
dimnames(table2) <- list(sim=1:500,
                         f=c("f_1","f_2","f_3"),
                         omit=dimnames(txs)[[3]])
for (i in 1:maxit){
  tmp <- tables[[i]][1:15,]
  tmp2 <- simss[[i]]
  for (omit in dimnames(txs)[[3]]){
    table2[i,,omit] <- (tmp$cum.lo[which(tmp$omit==omit)] < c(sum(10*ERF1(0:13)),sum(10*ERF2(0:13)),sum(10*ERF3(0:13))))&(tmp$cum.up[which(tmp$omit==omit)] > c(sum(10*ERF1(0:13)),sum(10*ERF2(0:13)),sum(10*ERF3(0:13))))
    for (f in c("f_1","f_2","f_3")){
      table1[((i-1)*10+1):(i*10),f,omit] <- apply(tmp2[,,f,omit],2,sum)[sample(1:1000,10)]
    }
  }
}
cum_med <- apply(table1,c(2,3),quantile,0.5)
cum_lo <- apply(table1,c(2,3),quantile,0.025)
cum_up <- apply(table1,c(2,3),quantile,0.975)
cover <- apply(table2,c(2,3),sum)/5
cum <- expand.grid(rownames(cum_med),colnames(cum_med))
cum$true <- NA
cum$true[which(cum$Var1 =="f_1")] <- round(sum(10*ERF1(0:13)),4)
cum$true[which(cum$Var1 =="f_2")] <- round(sum(10*ERF2(0:13)),4)
cum$true[which(cum$Var1 =="f_3")] <- round(sum(10*ERF3(0:13)),4)
cum$val <- round(as.vector(cum_med),4)
cum$lo <- round(as.vector(cum_lo),4)
cum$up <- round(as.vector(cum_up),4)
cum$ci <- paste(cum$lo,cum$up,sep = "-")
cum$crate <- round(as.vector(cover),2)
cum$bias <- round((cum$val/cum$true-1)*100,2)
cum$rmse <- NA
cum$rmse[which(cum$Var1 =="f_1")] <- apply(table1[,"f_1",], 2,function(x) sqrt(sum((x-sum(10*ERF1(0:13)))^2)/500))
cum$rmse[which(cum$Var1 =="f_2")] <- apply(table1[,"f_2",], 2,function(x) sqrt(sum((x-sum(10*ERF2(0:13)))^2)/500))
cum$rmse[which(cum$Var1 =="f_3")] <- apply(table1[,"f_3",], 2,function(x) sqrt(sum((x-sum(10*ERF3(0:13)))^2)/500))
cum$rmse <- round(cum$rmse,4)
cum<-cum[c(1:3,10:15,4:9),c(-5,-6)]
write.csv(cum, file = paste0("table_sensitive_rho=",rho,".csv"))

