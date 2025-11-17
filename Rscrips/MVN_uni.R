#-------------------------------------------------------------------------------
#library
#-------------------------------------------------------------------------------
#Moments
library(moments)




#-------------------------------------------------------------------------------
#functions
#-------------------------------------------------------------------------------


#-------------------------------------------------------------------------------
#inverse burr W



rinvburr <- function(n, c, k){
  
  u=runif(n)
  
  ((u)^(-1/k) - 1)^(-1/c)
  
}     


#-------------------------------------------------------------------------------
#Expectacion W

EW <- function(c,k) {
  
  ew=k*gamma(k+1/c)*gamma(1-1/c)/gamma(k+1)
  
  return(ew)
  
}




#-------------------------------------------------------------------------------
#VAR W

VarW <- function(c,k) {
  
  
  EW1=k*gamma(k+1/c)*gamma(1-1/c)/gamma(k+1)
  
  
  
  EW2=k*gamma(k+2/c)*gamma(1-2/c)/gamma(k+1)
  
  
  varw=EW2-EW1**2
  
   return(varw)
  
}


#-------------------------------------------------------------------------------
#momentos no centrados de orden r


EWr <- function(r,c,k){
  
  
  ewr=k*gamma(k+r/c)*gamma(1-r/c)/gamma(k+1)
  
  return(ewr)
  
}

#-------------------------------------------------------------------------------
#expectation emvnmib


emvnmib1 <- function(er,lambda,EW){
  
       mu=er+lambda*EW
       
       return(mu)
  
}


#-------------------------------------------------------------------------------
#expectation varmvnmib


varmvnmib1 <- function(EW,omega,VarW,lambda){
  
         varx=EW*omega+VarW(c,k)*lambda**2
         
         return(varx)
  
}






#-------------------------------------------------------------------------------
#Model mvnmib
#-------------------------------------------------------------------------------


#-------------------------------------------------------------------------------
#model parameter

er<-0
lambda<-2
k<-3
c<-3
omega<-4

#-------------------------------------------------------------------------------
#random Sample

n<-100000

w<-rinvburr(n,c,k)

z<-rnorm(n,0,sqrt(omega))


x<-er+lambda*w+sqrt(w)*z
















#-------------------------------------------------------------------------------
#histogram

hist(x,breaks = 200,probability = T)

max(x)
min(x)



#-------------------------------------------------------------------------------
#mean

#population mean


emvnmib1(er,lambda,EW(c,k))

#sample mean

mean(x)


#-------------------------------------------------------------------------------
#variance

#population variance



varmvnmib1(EW(c,k),omega,VarW(c,k),lambda)


#sample variance

var(x)


#-------------------------------------------------------------------------------
#skewness mu3/sigma3


#sample skewness

skewness(x)


#-------------------------------------------------------------------------------
#kurtosis mu4/sigma4

#sample kurtosis

kurtosis(x)






#-------------------------------------------------------------------------------
#Inverse Burr
#-------------------------------------------------------------------------------


k<-5
c<-5


#Montecarlo

w<-rinvburr(n,c,k)



EW(c,k)

mean(w)

VarW(c,k)

var(w)


#Skewness mu3/sigma3

skewness(x)

#Kurtosis mu4/sigma4

kurtosis(x)











