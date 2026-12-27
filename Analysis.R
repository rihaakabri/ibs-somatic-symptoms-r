# Somatic symptom burden in irritable bowel syndrome
# Reproduction script for Tables 1-3, S1-S15 and Figures 1-2, S1-S2.
# Use a fresh private working directory containing authorized data.csv.
# Base R plus standard stats, graphics and grDevices. See README.
# Counts are study-specific checks, not defaults for other populations.
options(stringsAsFactors=FALSE)
RNGkind("Mersenne-Twister","Inversion","Rejection")
# 1. Restrict the cohort before scoring or imputation.
set.seed(814)
d <- read.csv("data.csv",na.strings=c(""," ","NA"),strip.white=TRUE)
stopifnot(nrow(d)==310,sum(is.na(d$age))==1,
          sum(d$age<18,na.rm=TRUE)==5)
d <- subset(d,!is.na(age) & age>=18)
stopifnot(nrow(d)==304,!anyDuplicated(d$casenumber))
ss <- with(d,i1b+10*i2+i3b+i4+i5)
stopifnot(sum(!is.na(ss))==287,sum(ss!=d$IBSsss,na.rm=TRUE)==26)
stopifnot(all(na.omit(d$sex) %in% 1:2),
 all(na.omit(d$IBSsubtype) %in% 1:4),
 all(na.omit(d$i2) %in% 0:10),
 all(na.omit(ss)>=0 & na.omit(ss)<=500))
keys <- list(Somatic=c(1,4,7,10,13,16),A=c(1,8,9,10,14,15,19),
 B=c(2,3,4,7,22),C=c(5,13,16,17,23,26),D=c(6,11,12,21,24),
 Whiteley=1:7,Stress=1:10)
prefix <- c("BSI",rep("EMO",4),"WHT","PSS")
items <- Map(function(k,p) as.matrix(d[paste0(p,k)]),keys,prefix)
bounds <- list(0:3,1:5,1:5,1:5,1:5,0:4,0:4)
for(j in seq_along(items)) {
 observed <- items[[j]][!is.na(items[[j]])]
 stopifnot(all(observed %in% bounds[[j]]))
}
revkey <- c(4,5,7,8)
items$Stress[,revkey] <- 4-items$Stress[,revkey]
score <- function(x) ifelse(rowMeans(!is.na(x))>=.8,
 rowMeans(x,na.rm=TRUE)*ncol(x),NA_real_)
s <- cbind(sapply(items,score),Age=d$age,Male=d$sex-1,Subtype=d$IBSsubtype)
alpha <- function(x) {
 k <- ncol(x)
 k/(k-1)*(1-sum(diag(cov(x)))/var(rowSums(x)))
}
rel <- lapply(items,function(x){
 a <- na.omit(x)
 c(n=nrow(a),alpha=alpha(a),sapply(seq_len(ncol(a)),function(j) alpha(a[,-j])))
})
write.csv(sapply(rel,function(x)x[1:2]),"alpha_R.csv")
write.csv(cor(s[,1:7],use="pairwise.complete.obs",method="spearman"),"rho_R.csv")
mu <- colMeans(s,na.rm=TRUE)
z <- s
z[,2:6] <- sweep(s[,2:6],2,mu[2:6])
z[,8] <- s[,8]-mu[8]
design <- function(a) {
 t <- a[,10]
 cbind(Intercept=1,a[,2:9],IBSD=1*(t==2),IBSM=1*(t==3),
 IBSU=1*(t==4))
}
# 2. HC3 sandwich with squared residuals divided by (1 - leverage)^2
hc <- function(x,y) {
 stopifnot(qr(x)$rank==ncol(x),length(y)==nrow(x))
 H <- solve(crossprod(x),t(x))
 b <- drop(H%*%y)
 u <- y-drop(x%*%b)
 h <- rowSums(x*t(H))
 G <- sweep(H,2,u/(1-h),"*")
 list(b=b,V=tcrossprod(G),u=u,h=h,R2=1-sum(u^2)/sum((y-mean(y))^2))
}
report <- function(f) {
 e <- sqrt(diag(f$V))
 cbind(B=f$b,SE=e,low=f$b-1.96*e,high=f$b+1.96*e)
}
ok <- complete.cases(z)
a <- z[ok,]
X <- design(a)
y <- a[,1]
f <- hc(X,y)
stopifnot(length(y)==291)
write.csv(report(f),"observed_R.csv")
# Unadjusted slopes on the same observed rows as Table 2 (Table S15).
unadj <- t(sapply(2:7,function(j) report(hc(X[,c(1,j)],y))[2,]))
rownames(unadj) <- colnames(X)[2:7]
write.csv(unadj,"S15_unadjusted.csv")

ii <- ok & !is.na(ss)
stopifnot(sum(ii)==275)
write.csv(report(hc(design(z[ii,]),z[ii,1])),"matched_R.csv")
write.csv(report(hc(cbind(design(z[ii,]),Severity=ss[ii]/100),z[ii,1])),
 "severity_R.csv")
cook <- f$u^2*f$h/(ncol(X)*sum(f$u^2)/(nrow(X)-ncol(X))*(1-f$h)^2)
keep <- cook<=4/nrow(X)
write.csv(report(hc(X[keep,],y[keep])),"influence_R.csv")
strict <- ok & complete.cases(do.call(cbind,items))
write.csv(report(hc(design(z[strict,]),z[strict,1])),"strict_R.csv")
non <- z
non[,1] <- rowSums(items$Somatic[,-3])
non <- na.omit(non)
write.csv(report(hc(design(non),non[,1])),"nonGI_R.csv")
sq <- X[,2:6]^2
colnames(sq) <- paste0(colnames(sq),"_squared")
write.csv(report(hc(cbind(X,sq),y)),"squares_R.csv")
blocks <- list(7:11,c(7:11,5:6),c(7:11,5:6,1:4))
write.csv(sapply(blocks,function(j) hc(X[,c(1,j+1)],y)$R2),"blocks_R.csv")
ix <- ok & d$maritalstatus %in% 1:4 & !is.na(d$education)
ed <- d$education[ix]
mm <- factor(d$maritalstatus[ix])
for(k in 0:2) {
 xx <- design(z[ix,])
 if(k==1) xx <- cbind(xx,model.matrix(~ed+mm)[,-1])
 if(k==2) xx <- cbind(xx,model.matrix(~factor(ed)+mm)[,-1])
 write.csv(report(hc(xx,z[ix,1])),paste0("education",k,"_R.csv"))
}
# 3. Joint Gaussian regression sampler with categorical subtype.
post <- function(x,y) {
 W <- solve(crossprod(x))
 b <- W%*%crossprod(x,y)
 v <- y-x%*%b
 m <- ncol(y)
 L <- t(chol(crossprod(v)))
 A <- matrix(rnorm((nrow(x)-ncol(x))*m),ncol=m)
 S <- L%*%solve(crossprod(A))%*%t(L)
 list(b=b+t(chol(W))%*%matrix(rnorm(length(b)),ncol=m)%*%chol(S),Q=solve(S))
}
# Each model uses its own outcome likelihood and imputation chains.
runMI <- function(mods,seed,tag) {
 set.seed(seed)
 baseDesign <- design
 design <- function(a) {
  t <- a[,10]
  if(!length(mods)) return(baseDesign(a))
  P <- a[,mods+1,drop=FALSE]*a[,6]
  colnames(P) <- paste0("WI_",LETTERS[mods])
  cbind(Intercept=1,a[,2:9],IBSD=1*(t==2),IBSM=1*(t==3),IBSU=1*(t==4),P)
 }
mis <- is.na(z)
zc <- c(1,8:12)
draws <- partial <- list()
for(chain in 1:4) {
 a <- z
 for(j in 1:10) a[mis[,j],j] <- mean(a[,j],na.rm=TRUE)
 a[mis[,10],10] <- sample(1:4,sum(mis[,10]),TRUE)
 for(it in 1:2600) {
  x <- design(a)
  pp <- post(x[,zc],a[,2:7])
  yy <- post(x,a[,1,drop=FALSE])
  b <- drop(yy$b)
  tau <- yy$Q[1,1]
  pr <- rgamma(4,1+tabulate(a[,10],4))
  i <- mis[,10]
  ll <- matrix(0,sum(i),4)
  for(k in 1:4) {
   a[i,10] <- k
   xx <- design(a[i,])
   v <- a[i,2:7]-xx[,zc]%*%pp$b
   ll[,k] <- log(pr[k])-.5*(rowSums((v%*%pp$Q)*v)+
    tau*(a[i,1]-drop(xx%*%b))^2)
  }
  w <- exp(ll-apply(ll,1,max))
  a[i,10] <- apply(w,1,function(v) sample.int(4,1,prob=v))
  M <- design(a)[,zc]%*%pp$b
  # The outcome slope depends on the other member of each product.
  for(j in 1:6) {
   i <- mis[,j+1]
   xx <- design(a[i,])
   slope <- b[j+1]
   if(j %in% mods) slope <- slope+b[12+match(j,mods)]*xx[,6]
   if(j==5 && length(mods)) slope <- slope+drop(xx[,mods+1,drop=FALSE]%*%b[12+seq_along(mods)])
   prec <- pp$Q[j,j]+tau*slope^2
   grad <- -drop((a[i,2:7]-M[i,])%*%pp$Q[,j])+
    tau*slope*(a[i,1]-drop(xx%*%b))
   a[i,j+1] <- a[i,j+1]+grad/prec+rnorm(sum(i))/sqrt(prec)
  }
  i <- mis[,1]
  a[i,1] <- drop(design(a[i,])%*%b)+rnorm(sum(i))/sqrt(tau)
  if(it>100 && it%%10==0) {
   k <- length(draws)+1
   draws[[k]] <- hc(design(a),a[,1])
   if(!length(mods)) {
    use <- rowSums(!mis[,1:7])>0
    partial[[k]] <- hc(design(a[use,]),a[use,1])
   }
  }
 }
}
betas <- do.call(rbind,lapply(draws,function(f)f$b))
B <- colMeans(betas)
# Rubin total covariance = mean HC3 plus (1 + 1/m) between fits.
V <- Reduce("+",lapply(draws,function(f)f$V))/1000+1.001*cov(betas)

stopifnot(nrow(betas)==1000,all(is.finite(V)))
write.csv(report(list(b=B,V=V)),paste0(tag,"_coef.csv"))
write.csv(V,paste0(tag,"_cov.csv"))
chainmeans <- rowsum(betas,rep(1:4,each=250))/250
write.csv(chainmeans,paste0(tag,"_chain_means.csv"))
stopifnot(min(eigen(V,symmetric=TRUE,only.values=TRUE)$values)>0)
write.csv(report(hc(design(z[ok,]),s[ok,1])),paste0(tag,"_observed.csv"))
if(!length(mods)) {
 u <- do.call(rbind,lapply(partial,function(f)f$b))
 vv <- Reduce("+",lapply(partial,function(f)f$V))/1000+1.001*cov(u)
 write.csv(report(list(b=colMeans(u),V=vv)),"Main_partial.csv")
 write.csv(sum(use),"Main_partialN.csv")
}
invisible(list(b=B,V=V))
}

# The next six calls are the slowest step. Each has a separate seed.
runMI(integer(0),820,"Main")
runMI(1,821,"A")
runMI(2,822,"B")
runMI(3,823,"C")
runMI(4,814,"D")
runMI(1:4,825,"Joint")
# Figure 1. Counts before the 310 records come from the manuscript.
stopifnot(sum(ok)==291,sum(ix)==290,sum(ii)==275)
pdf("Figure_1.pdf",width=7,height=9.5,pointsize=10,family="Helvetica")
par(mar=rep(0,4),xaxs="i",yaxs="i")
plot.new()
plot.window(c(0,700),c(950,0))
ink <- "#222222"
box1 <- function(x,y,h,txt,shade=FALSE,bold=FALSE) {
 w <- 318
 z <- seq(0,2*pi,length.out=161)
 polygon(x+w/2+(w/2-8)*sign(cos(z))+8*cos(z),
         y+h/2+(h/2-8)*sign(sin(z))+8*sin(z),
         col=if(shade) "#E8EEF6" else "white",border=ink,lwd=1.25)
 n <- length(txt)
 bullet <- startsWith(txt,"@")
 if(any(bullet)) points(rep(x+15,sum(bullet)),
   (y+h/2+(seq_len(n)-(n+1)/2)*15)[bullet],pch=16,cex=.65)
 txt <- sub("^@","  ",txt)
 text(if(x==10 || y==871) x+w/2 else x+12,y+h/2+(seq_len(n)-(n+1)/2)*15,
      txt,adj=c(if(x==10 || y==871) .5 else 0,.5),font=if(bold) 2 else 1,
      cex=if(x==10 || y==871) 1.02 else .98)
}
down <- function(y,end,side) {
 segments(169,y,169,end-5,col=ink,lwd=1.25)
 polygon(c(165,173,169),c(end-7,end-7,end-1),col=ink,border=NA)
 segments(169,side,366,side,col=ink,lwd=1.25)
 polygon(c(364,364,371),side+c(-4,4,0),col=ink,border=NA)
}
box1(10,8,90,c("Patients with Rome IV IBS referred by",
 "gastroenterologists at four private clinics",
 "Isfahan, Iran, Sep to Nov 2026",
 "100 booklets per clinic (n = 400)"),TRUE)
down(98,152,125)
box1(372,104,42,"Booklets not returned (n = 25)")
box1(10,152,50,c("Questionnaire booklets returned","n = 375"))
down(202,268,235)
box1(372,207,56,c("Invalid booklets (n = 35)",
 "Incomplete, defaced or unusable responses"))
box1(10,268,50,c("Booklets retained for screening","n = 340"))
down(318,482,400)
box1(372,324,152,c("Excluded after a brief interview (n = 30)",
 "@  Severe depression or current treatment",
 "    for depression (n = 5)",
 "@  Acute crisis (n = 5)","@  Anxiety disorder (n = 2)",
 "@  Obsessive-compulsive disorder (n = 4)",
 "@  Bipolar disorder (n = 2)",
 "@  Suspected psychotic symptoms (n = 3)",
 "@  Careless or inattentive responses (n = 9)"))
box1(10,482,50,c("Records remaining after interview","n = 310"))
down(532,612,572)
box1(372,540,64,c("Excluded at age verification (n = 6)",
 "@  Younger than 18 years (n = 5)","@  Age not recorded (n = 1)"))
box1(10,612,54,c("Adults included in the primary analysis",
 "with multiple imputation (n = 304)"),TRUE,TRUE)
down(666,764,715)
box1(372,674,82,c("Excluded from observed analysis (n = 13)",
 "@  No psychological responses or subtype (n = 4)",
 "@  Other missing scale scores (n = 7)",
 "@  Missing IBS subtype only (n = 2)"))
box1(10,764,50,c("Complete model variables after proration","n = 291"))
segments(169,814,169,846,lwd=1.25,col=ink)
segments(169,846,531,846,lwd=1.25,col=ink)
for(x in c(169,531)) {
 segments(x,846,x,866,lwd=1.25,col=ink)
 polygon(x+c(-4,4,0),c(864,864,870),col=ink,border=NA)
}
box1(10,871,70,c("Education and marital status analysis",
 "One invalid marital status code","n = 290"))
box1(372,871,70,c("IBS severity analysis",
 "Incomplete IBS-SSS items (n = 16)","n = 275"))
dev.off()


pdf("Figure_S2.pdf",width=8,height=5)
cols <- c("#067665","#153858","#AB4928")
par(mfrow=c(2,2),mar=c(4,4,1,1))
std <- f$u/sqrt(sum(f$u^2)/(nrow(X)-12)*(1-f$h))
plot(y-f$u,f$u,xlab="Fitted",ylab="Residual")
abline(h=0,col=cols[3])
qqnorm(std,main="")
qqline(std)
plot(y-f$u,sqrt(abs(std)),xlab="Fitted",ylab="Scale-location")
plot(cook,type="h",ylab="Cook distance",xlab="Observation")
abline(h=4/nrow(X),col=cols[3])
dev.off()

# Descriptives, psychometrics and sensitivity checks
d$disease_duration[which(d$disease_duration>12*d$age)] <- NA
d$maritalstatus[!d$maritalstatus %in% 1:4] <- NA
des <- cbind(s,Duration=d$disease_duration,Severity=ss)
# Tables S1-S3 and the IBS severity audit. Export counts only.
write.csv(crossprod(!is.na(s[,1:7])),"pairwise_n.csv")
missing <- colSums(is.na(cbind(des,Education=d$education,
 Marital=d$maritalstatus)))
write.csv(data.frame(missing,percent=100*missing/nrow(d)),"missing.csv")
audit <- c(complete=sum(!is.na(ss)),both=sum(complete.cases(ss,d$IBSsss)),
 different=sum(ss!=d$IBSsss,na.rm=TRUE),
 recovered=sum(!is.na(ss)&is.na(d$IBSsss)),
 incomplete=sum(is.na(ss)),stored_only=sum(is.na(ss)&!is.na(d$IBSsss)))
stopifnot(all(audit==c(287,284,26,3,17,16)))
write.csv(audit,"severity_audit.csv")
write.csv(t(apply(des,2,function(x) {
 x <- x[is.finite(x)]
 c(n=length(x),mean=mean(x),sd=sd(x),median=median(x),min=min(x),max=max(x))
})),"description_R.csv")
categorical <- lapply(d[c("sex","IBSsubtype","education","maritalstatus")],
 function(x)table(x,useNA="always"))
capture.output(categorical,file="counts_R.txt")
d$BSI6[d$BSI6>3] <- NA
scales <- c(items,list(Depression=as.matrix(d[paste0("BSI",seq(2,17,3))]),
 Anxiety=as.matrix(d[paste0("BSI",seq(3,18,3))])))
set.seed(815)
details <- summarylist <- list()
for(k in names(scales)) {
 m <- na.omit(scales[[k]])
 n <- nrow(m)
 p <- ncol(m)
 rr <- sapply(1:p,function(j)cor(m[,j],rowSums(m[,-j])))
 aa <- sapply(1:p,function(j)alpha(m[,-j]))
 details[[k]] <- data.frame(scale=k,item=colnames(m),n=n,alpha=alpha(m),
  rest=rr,deleted=aa)
 ci <- quantile(replicate(1500,alpha(m[sample.int(n,n,TRUE),])),c(.025,.975))
 eig <- function(x)eigen(cor(x),symmetric=TRUE,only.values=TRUE)$values
 limits <- apply(replicate(500,eig(apply(m,2,sample))),1,quantile,.95)
 roots <- sum(cumprod(eig(m)>limits))
 # Single-factor ML omega on standardized items, only for one-root scales
 om <- NA_real_
 if(roots==1) {
  fit1 <- try(factanal(m,1,rotation="none"),silent=TRUE)
  if(!inherits(fit1,"try-error")) {
   L <- as.numeric(fit1$loadings)
   om <- sum(L)^2/(sum(L)^2+sum(fit1$uniquenesses))
  }
 }
 summarylist[[k]] <- c(n,alpha(m),ci,range(rr),range(aa),roots,om)
 if(k=="Stress") {
  pc <- eigen(cor(m))
  W <- sweep(pc$vectors[,1:2],2,sqrt(pc$values[1:2]),"*")
  W <- sweep(W,2,sign(c(W[1,1],W[4,2])),"*")
  colnames(W) <- c("PC1","PC2")
  write.csv(cbind(W,eigenvalue=pc$values,limit95=limits),"pss_R.csv")
 }
}
write.csv(do.call(rbind,details),"items_R.csv",row.names=FALSE)
reliability <- do.call(rbind,summarylist)
colnames(reliability) <- c("n","alpha","low","high","rest_min","rest_max",
 "deleted_min","deleted_max","roots","omega")
write.csv(reliability,"reliability_R.csv")
set.seed(816)
student <- replicate(5000,{
 i <- sample.int(nrow(X),nrow(X),TRUE)
 h <- hc(X[i,],y[i])
 (h$b-f$b)/sqrt(diag(h$V))
})
# Pivot inversion uses the upper quantile for the lower endpoint.
boot <- f$b-sqrt(diag(f$V))*t(apply(student,1,quantile,c(.975,.025)))
colnames(boot) <- c("low","high")
write.csv(boot,"bootstrap_R.csv")
# Check quadratic terms, block increments and historical scoring
wald <- function(g,i) {
 b <- g$b[i]
 q <- drop(crossprod(b,solve(g$V[i,i],b)))
 c(Wald=q,df=length(i),p=pchisq(q,length(i),lower.tail=FALSE))
}
L <- list(8:12,6:7,2:5,13:16)
X4 <- cbind(X,X[,2:5]*X[,6])
rs <- numeric(4)
ids <- 1
tests <- list()
for(j in 1:4) {
 ids <- c(ids,L[[j]])
 g <- hc(X4[,ids],y)
 rs[j] <- g$R2
 tests[[j]] <- wald(g,match(L[[j]],ids))
}
block_tests <- do.call(rbind,tests)
rownames(block_tests) <- c("Clinical","WorryStress","EPQ","Products")
colnames(block_tests) <- c("Wald","df","p")
write.csv(block_tests,"wald_R.csv")
old <- items
old$Stress[,revkey] <- 4-old$Stress[,revkey]
o <- z
o[,1:7] <- sapply(old,function(m)ifelse(rowSums(!is.na(m))>0,
 rowSums(m,na.rm=TRUE),NA_real_))
o[,2:6] <- sweep(o[,2:6],2,colMeans(o[,2:6],na.rm=TRUE))
o <- na.omit(o)
write.csv(report(hc(design(o),o[,1])),"historical_R.csv")
# S12: exploratory check of WI-7 interactions on common observed rows
stopifnot(nrow(X)==291,ncol(X)==12,length(y)==291)
baseX <- X[,1:12]
products <- X[,2:5]*X[,6]
single <- t(sapply(1:4,function(j) {
 g <- hc(cbind(baseX,products[,j]),y)
 b <- g$b[13]
 se <- sqrt(g$V[13,13])
 unname(c(b,b-1.96*se,b+1.96*se,2*pnorm(-abs(b/se))))
}))
colnames(single) <- c("B","Lower","Upper","P")
joint <- hc(cbind(baseX,products),y)
i <- 13:16
se <- sqrt(diag(joint$V)[i])
out12 <- data.frame(Dimension=LETTERS[1:4],single,
 Holm=p.adjust(single[,4],"holm"),Joint=joint$b[i],
 JointLow=joint$b[i]-1.96*se,JointHigh=joint$b[i]+1.96*se)
write.csv(out12,"S12.csv",row.names=FALSE)
write.csv(wald(joint,i),"S12_omnibus.csv")


write.csv(c(hc(design(o),o[,1])$R2,sum((y-mean(y))^2)),"fit.csv")
write.csv(wald(hc(cbind(X,X[,2:6]^2),y),13:17),"curve.csv")
write.csv(rs,"rs.csv")
# Table S4 uses Gaussian information criteria and HC3 block tests.
k <- c(6,8,12,16)
n <- length(y)
deviance <- n*(log(2*pi)+1+log((1-rs)*sum((y-mean(y))^2)/n))
write.csv(data.frame(R2=rs,adjusted=1-(1-rs)*(n-1)/(n-k),
 delta=c(rs[1],diff(rs)),block_tests,AIC=deviance+2*(k+1),
 BIC=deviance+log(n)*(k+1)),"S4.csv")
write.csv(c(flagged=sum(!keep),max_vif=max(diag(solve(cor(X[,-1])))),
 complete_items=sum(strict),five_item=nrow(non),historical=nrow(o),
 max_cook=max(cook)),"checks.csv")
# Pooled interaction contrasts and figures.
getfit <- function(tag) {
 b <- read.csv(paste0(tag,"_coef.csv"),row.names=1)
 V <- as.matrix(read.csv(paste0(tag,"_cov.csv"),row.names=1))
 list(b=setNames(b$B,rownames(b)),V=V)
}
fits <- lapply(LETTERS[1:4],getfit)
all4 <- getfit("Joint")

summ <- function(g,i) {
 est <- unname(g$b[i])
 se <- sqrt(unname(diag(g$V)[i]))
 cbind(B=est,SE=se,Lower=est-1.96*se,Upper=est+1.96*se,
       P=2*pnorm(-abs(est/se)))
}
sing <- do.call(rbind,lapply(fits,summ,i=13))
joint4 <- summ(all4,13:16)
for(k in c("sing","joint4")) {
 t <- get(k)
 write.csv(data.frame(Dimension=LETTERS[1:4],t,Holm=p.adjust(t[,5],"holm")),
  paste0(k,"_tests.csv"),row.names=FALSE)
}
idx <- 13:16
bv <- all4$b[idx]
tv <- all4$V[idx,idx]
W <- drop(crossprod(bv,solve(tv,bv)))
write.csv(data.frame(Wald=W,df=4,P=pchisq(W,4,lower.tail=FALSE)),
 "Joint_test.csv",row.names=FALSE)
# Conditional WI slopes in the simultaneous model, other dimensions at means
sl <- list()
sds <- apply(s[,2:5],2,sd,na.rm=TRUE)
for(j in 1:4) {
 delta <- (-1:1)*sds[j]
 g <- cbind(1,delta)
 pos <- c(6,12+j)
 est <- drop(g%*%all4$b[pos])
 se <- sqrt(diag(g%*%all4$V[pos,pos]%*%t(g)))
 sl[[j]] <- data.frame(Dim=LETTERS[j],Level=-1:1,Raw=mu[j+1]+delta,
  B=est,SE=se,Lower=est-1.96*se,Upper=est+1.96*se)
}
write.csv(do.call(rbind,sl),"Joint_slopes.csv",row.names=FALSE)
pdf("Figure_2.pdf",width=8.6,height=4.9,pointsize=11)
par(mar=c(4.5,13,2.4,1),las=1)
labs <- c("A   Tolerance","B   Awareness and\ndifferentiation",
 "C   Communication\nand regulation","D   Experience\nand expression")
pal <- c("#066B68","#AE4F2A")
plot(NA,xlim=c(-.024,.034),ylim=c(.45,4.55),axes=FALSE,
 xlab="Change in the WI-7 slope per EPQ point",ylab="")
axis(1,at=(-2:3)/100,labels=sprintf("%.2f",(-2:3)/100),col="#74888D")
abline(v=(-2:3)/100,col="#DFE5E7")
abline(v=0,col="#52646A",lty=2,lwd=1.4)
for(j in 1:4) mtext(labs[j],side=2,at=5-j,line=1,adj=1,cex=.91)
for(j in 1:2) {
 g <- list(sing,joint4)[[j]]
 h <- 4:1+c(.12,-.12)[j]
 segments(g[,3],h,g[,4],h,col=pal[j],lwd=2)
 points(g[,1],h,pch=c(16,18)[j],cex=1.3,col=pal[j])
}
legend("top",inset=c(0,-.14),xpd=NA,bty="n",horiz=TRUE,
 legend=c("One interaction at a time","All four together"),col=pal,pch=c(16,18))
dev.off()
pdf("Figure_S1.pdf",width=9,height=5.6,pointsize=11)
par(mfrow=c(2,2),mar=c(3.2,4.2,2,1),mgp=c(2.2,.65,0),las=1)
for(j in 1:4) {
 z1 <- sl[[j]]
 plot(NA,xlim=c(-1.3,1.3),ylim=c(-.03,.39),xaxt="n",xlab="",
      ylab="WI-7 slope",bty="l")
 title(main=c("A   Tolerance","B   Awareness and differentiation",
  "C   Communication and regulation","D   Experience and expression")[j],
  adj=0,cex.main=1)
 axis(1,at=-1:1,labels=c("-1 SD","Mean","+1 SD"))
 abline(h=0,lty=2,col="grey50")
 arrows(-1:1,z1$Lower,-1:1,z1$Upper,angle=90,code=3,length=.05,col=pal[1])
 lines(-1:1,z1$B,type="b",pch=16,col=pal[1],lwd=2)
}
dev.off()

# Joint main-effect test in the pooled additive model, distinct from S4.
write.csv(wald(getfit("Main"),2:5),"Main_EPQ_test.csv")
capture.output(sessionInfo(),file="session.txt")
