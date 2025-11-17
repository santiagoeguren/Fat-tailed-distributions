#-------------------------------------------------------------------------------
#library
#-------------------------------------------------------------------------------
library(whitening)
library(mvtnorm)
#Moments
library(moments)
#sovol
library(randtoolbox) 

#-------------------------------------------------------------------------------
#functions
#-------------------------------------------------------------------------------


inverse.burr = function(u, c, k){
  
  ((u)^(-1/k) - 1)^(-1/c)
  
}     



#-------------------------------------------------------------------------------
#Model 
#-------------------------------------------------------------------------------

er=matrix(c(1,1), ncol = 1, nrow = 2)
er


lamda=matrix(c( 0.7071068,0.7071068), ncol = 1, nrow = 2)
lamda




var1=2
var2=2

rho=0.5

cov12=rho*sqrt(var1)*sqrt(var2)

omega=matrix(c(var1,cov12,cov12,var2), ncol = 2, nrow = 2)
omega



eig=eigen(omega)

eig$values
alphae=3
eig$vectors





mediay=matrix(c(0,0), ncol = 1, nrow = 2)
mediay


c=5
k=5


#-------------------------------------------------------------------------------
#Mean and cov
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
#mean

r=1
EW=k*gamma(k+r/c)*gamma(1-r/c)/gamma(k+1)

mu=er+lamda*EW
mu


#-------------------------------------------------------------------------------
#cov


r=1

mu_prima_1=k*gamma(k+r/c)*gamma(1-r/c)/gamma(k+1)

r=2

mu_prima_2=k*gamma(k+r/c)*gamma(1-r/c)/gamma(k+1)
mu_prima_2

VaRW=mu_prima_2-mu_prima_1**2


sigma=EW*omega+lamda %*% t(lamda)
sigma

#-------------------------------------------------------------------------------
#generar muestra

x=NULL
xp=matrix(c(3,3), ncol = 2, nrow = 1)

n=100000

for (i in 1:n) {
  

y=rmvnorm(1, mean = mediay, sigma = omega)
w=inverse.burr(runif(1,0,1),c,k)
#w=5
y

xp[1,1]=er[1,1]+lamda[1,1]*w+sqrt(w)*y[1,1]
xp[1,2]=er[2,1]+lamda[2,1]*w+sqrt(w)*y[1,2]


x=rbind(x,xp)
x

}

head(x)

plot(x[,1],x[,2])

#-------------------------------------------------------------------------------
#estimation
#-------------------------------------------------------------------------------

mu
mean(x[,1])
mean(x[,2])


sigma
var(x[,1])
var(x[,2])
cov(x[,1],x[,2])

skewness(x[,1])
skewness(x[,2])


kurtosis(x[,1])
kurtosis(x[,2])

#-------------------------------------------------------------------------------
#kumulants

m1=mean(x[,1])                        # Primer momento (media)
m2=mean((x[,1] - m1)^2)              # Segundo momento centrado (varianza)
m3=mean((x[,1] - m1)^3)              # Tercer momento centrado
m4=mean((x[,1] - m1)^4)              # Cuarto momento centrado

# Cumulantes (fórmulas explícitas)
k1=m1                            # Primer cumulante = media
k2=m2                            # Segundo cumulante = varianza
k3=m3                            # Tercer cumulante = m3
k4=m4 - 3*m2^2                   # Cuarto cumulante

c(k1, k2, k3, k4)





m1=mean(x[,2])                        # Primer momento (media)
m2=mean((x[,2] - m1)^2)              # Segundo momento centrado (varianza)
m3=mean((x[,2] - m1)^3)              # Tercer momento centrado
m4=mean((x[,2] - m1)^4)              # Cuarto momento centrado

# Cumulantes (fórmulas explícitas)
k1=m1                            # Primer cumulante = media
k2=m2                            # Segundo cumulante = varianza
k3=m3                            # Tercer cumulante = m3
k4=m4 - 3*m2^2                   # Cuarto cumulante

c(k1, k2, k3, k4)








#-------------------------------------------------------------------------------
#whitening
#-------------------------------------------------------------------------------


#-------------------------------------------------------------------------------
#1 forma

whiteningMatrix(sigma, method = "ZCA")



#-------------------------------------------------------------------------------
#2 forma




eig=eigen(sigma)

eig$values
eig$vectors

# Matriz diagonal con lambda^{-1/2}
Lambda_inv_sqrt=diag(1 / sqrt(eig$values))

Lambda_inv_sqrt

# Calcular Sigma^{-1/2}
Sigma_inv_sqrt=eig$vectors %*% Lambda_inv_sqrt %*% t(eig$vectors)

# Mostrar resultado
Sigma_inv_sqrt

#-------------------------------------------------------------------------------
#transformar la muestra



z1=(x[,1]-mu[1,1])*Sigma_inv_sqrt[1,1]+(x[,2]-mu[2,1])*Sigma_inv_sqrt[1,2]

z2=(x[,1]-mu[1,1])*Sigma_inv_sqrt[2,1]+(x[,2]-mu[2,1])*Sigma_inv_sqrt[2,2]

z=as.matrix(cbind(z1,z2))
head(z)

plot(z[,1],z[,2])


mu
mean(z[,1])
mean(z[,2])


sigma
var(z[,1])
var(z[,2])

cov(z[,1],z[,2])


skewness(x[,1])
skewness(z[,1])

skewness(x[,2])
skewness(z[,2])


kurtosis(x[,1])
kurtosis(z[,1])

kurtosis(x[,2])
kurtosis(z[,2])


#-------------------------------------------------------------------------------
#kumulants

m1=mean(z[,1])                        # Primer momento (media)
m2=mean((z[,1] - m1)^2)              # Segundo momento centrado (varianza)
m3=mean((z[,1] - m1)^3)              # Tercer momento centrado
m4=mean((z[,1] - m1)^4)              # Cuarto momento centrado

# Cumulantes (fórmulas explícitas)
k1=m1                            # Primer cumulante = media
k2=m2                            # Segundo cumulante = varianza
k3=m3                            # Tercer cumulante = m3
k4=m4 - 3*m2^2                   # Cuarto cumulante

c(k1, k2, k3, k4)
skewness(z[,1])
skewness(x[,1])




m1=mean(z[,2])                        # Primer momento (media)
m2=mean((z[,2] - m1)^2)              # Segundo momento centrado (varianza)
m3=mean((z[,2] - m1)^3)              # Tercer momento centrado
m4=mean((z[,2] - m1)^4)              # Cuarto momento centrado

# Cumulantes (fórmulas explícitas)
k1=m1                            # Primer cumulante = media
k2=m2                            # Segundo cumulante = varianza
k3=m3                            # Tercer cumulante = m3
k4=m4 - 3*m2^2                   # Cuarto cumulante

c(k1, k2, k3, k4)
skewness(z[,2])
skewness(x[,2])

#-------------------------------------------------------------------------------
#K3X
#-------------------------------------------------------------------------------



r=1

mu_prima_1=k*gamma(k+r/c)*gamma(1-r/c)/gamma(k+1)
k1=mu_prima_1


r=2

mu_prima_2=k*gamma(k+r/c)*gamma(1-r/c)/gamma(k+1)
mu_prima_2

k2=mu_prima_2-mu_prima_1**2


r=3

mu_prima_3=k*gamma(k+r/c)*gamma(1-r/c)/gamma(k+1)

k3=mu_prima_3-3*mu_prima_1*mu_prima_2+2*mu_prima_1^3


K3X=kronecker(k3*(lamda %*%t(lamda)),lamda)+

kronecker(k2*lamda,omega)+

(k2*as.vector(omega))%*%t(lamda)+

kronecker(k2*omega,lamda)

K3X



#-------------------------------------------------------------------------------
#K3Z
#-------------------------------------------------------------------------------


nn=Sigma_inv_sqrt%*%lamda
Ip=diag(2)


K3Z=kronecker((k3-(3*k2*k2)/(k1))*nn%*%t(nn),nn)+

k2/k1*(  kronecker(nn,Ip)+ as.vector(Ip)%*%t(nn)+   kronecker(Ip,nn))

K3Z


#-------------------------------------------------------------------------------
#theorem 1
#-------------------------------------------------------------------------------

t(K3X)%*%kronecker(lamda,lamda)

as.numeric((k3*(t(lamda)%*%lamda)**2+3*alphae*k2*(t(lamda)%*%lamda)))*lamda


#-------------------------------------------------------------------------------
#theorem 2
#-------------------------------------------------------------------------------

v=matrix(c(3/5,4/5), ncol = 1, nrow = 2)
norm(v,type="2")

v=matrix(c(-1,0), ncol = 1, nrow = 2)
norm(v,type="2")


v=matrix(c(0,1), ncol = 1, nrow = 2)
norm(v,type="2")


v=matrix(c(sin(23.5),cos(23.5)), ncol = 1, nrow = 2)
norm(v,type="2")


#maximiza skewness

v=(Sigma_inv_sqrt%*%lamda)/as.numeric(sqrt(t(lamda)%*%solve(sigma)%*%lamda))
norm(v,type="2")


v


kronecker(t(v),t(v))%*% K3Z %*% v
skewness(v[1]*z[,1]+v[2]*z[,2])

lamtsigmain=t(lamda) %*% solve(sigma)
lamtsigmain
#norm(lamtsigmain,type="2")

skewness(lamtsigmain[1,1]*x[,1]+lamtsigmain[1,2]*x[,2])



lamtoemgain=t(lamda) %*% solve(omega)
lamtoemgain
#norm(lamtsigmain,type="2")

skewness(lamtoemgain[1,1]*x[,1]+lamtoemgain[1,2]*x[,2])



#esto es lo que no me da

(k3-((3*k2*k2)/(k1)) )*((t(nn)%*%v)**3) + ((3*k2)/(k1)) * (t(v)%*%nn)**2

((t(v)%*%nn)**2)*((k3-((3*k2^2)/k1))*t(nn)%*%v+(3*k2/k1))

#-------------------------------------------------------------------------------
#probabilidad
#-------------------------------------------------------------------------------



#-------------------------------------------------------------------------------
#monte carlo

x=NULL
xp=matrix(c(NA,NA), ncol = 2, nrow = 1)
xp

n=10000
i=1

for (i in 1:n) {
  
  
  y=rmvnorm(1, mean = mediay, sigma = omega)
  w=inverse.burr(runif(1,0,1),c,k)
  #w=5
  y
  omega
  
  xp[1,1]=er[1,1]+lamda[1,1]*w+sqrt(w)*y[1,1]
  xp[1,2]=er[2,1]+lamda[2,1]*w+sqrt(w)*y[1,2]
  
  
  x=rbind(x,xp)
  x
  
}

head(x)

plot(x[,1],x[,2])


mean(apply(x, 1, function(x) all(x <= 2.5)))




#-------------------------------------------------------------------------------
#monte sovol

x=NULL
xp=matrix(c(NA,NA), ncol = 2, nrow = 1)
xp

n=10000
i=1

u_rqmc=sobol(n, dim = 1, scrambling = 1, normal = FALSE)


U_rqmc=sobol(n, dim = 2, scrambling = 1, normal = FALSE)
U_rqmc
Z_rqmc=qnorm(U_rqmc)
Z_rqmc
y=Z_rqmc %*% chol(omega)
y

plot(y[,1], y[,2])


for (i in 1:n) {
  
  
  
  w=inverse.burr(u_rqmc[i],c,k)
  #w=5
  y
  omega
  
  xp[1,1]=er[1,1]+lamda[1,1]*w+sqrt(w)*y[i,1]
  xp[1,2]=er[2,1]+lamda[2,1]*w+sqrt(w)*y[i,2]
  
  
  x=rbind(x,xp)
  x
  
}

head(x)

plot(x[,1],x[,2])


mean(apply(x, 1, function(x) all(x <= 2.5)))



#-------------------------------------------------------------------------------
#Estimacion
#-------------------------------------------------------------------------------



fit_custom=fit_mvm_invburr_mv2_ecme_custom(x, maxiter = 80, grid_len = 150)
print(fit_custom[c("mu","beta","Sigma","c","k")])
plot(fit_custom$loglik, type="l", main="Convergencia EM-ECME Inverse Burr (c,k)")


er
lamda
omega
c
k
