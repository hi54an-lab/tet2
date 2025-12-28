#固定delta
#1000次
delta=0


z2stat <- function (p1x,nx,p1y,ny,dif){
  diff = p1x-p1y-dif
  if ( abs(diff) == 0 ) {
    fmdiff = 0}
  else{
    t = ny/nx
    a = 1+t
    b = -(1+ t + p1x + t*p1y + dif*(t+2))
    c = dif*dif + dif*(2*p1x + t +1) + p1x + t*p1y
    d = -p1x*dif*(1+dif)
    v = (b/a/3)^3 - b*c/(6*a*a) + d/a/2
    s = sqrt( (b/a/3)^2 - c/a/3)
    if(v>0){
      u=s}else{
        u=-s}
    kr=v/u^3
    if(kr<(-1)){
      kr=-1
    }else if(kr>1){
      kr=1
    }else{
      kr=kr
    }
    w = (3.141592654+acos(kr))/3
    p1d = 2*u*cos(w) - b/a/3
    p2d = p1d - dif
    var = p1d*(1-p1d)/nx + p2d*(1-p2d)/ny
    fmdiff = diff^2/var
  }
  return(fmdiff)
}




mndiffci <- function(x1,n1,x2,n2){
  conflev=0.95
  px = x1/n1
  py = x2/n2
  z = qchisq(conflev,1)
  proot = px-py
  dp = 1-proot
  niter = 1
  while(niter <= 50){
    dp = 0.5*dp
    up2 = proot+dp
    score = z2stat(px,n1,py,n2,up2)
    if(score<z){ proot = up2 }
    niter = niter+1
    if((dp<0.0000001) || (abs(z-score)<.000001)){
      niter = 51
      ul = up2}
  } 
  
  proot = px-py
  dp = 1+proot
  niter = 1
  while(niter <= 50){
    dp = 0.5*dp
    low2 = proot-dp
    score = z2stat(px,n1,py,n2,low2)
    if(score<z){ proot = low2 }
    niter = niter+1
    if((dp<0.0000001) || (abs(z-score)<.000001)){
      ll = low2
      niter = 51}
  }
  c(ll,ul)
}


finterval=function(m,n,x,y,method){
  
  z=qnorm(0.975)
  z2=z^2
  
  if(method=="Jeffreys"){
    
    p1wave=(x+(1/2))/(m+1)
    p2wave=(y+(1/2))/(n+1)
    deltawave=p1wave-p2wave
    l=deltawave-z*sqrt(((p1wave*(1-p1wave))/m)+((p2wave*(1-p2wave))/n))
    u=deltawave+z*sqrt(((p1wave*(1-p1wave))/m)+((p2wave*(1-p2wave))/n))
    
  }else if(method=="Wald"){
    
    p1hat=x/m
    p2hat=y/n
    deltahat=p1hat-p2hat
    l=deltahat-z*sqrt(((p1hat*(1-p1hat))/m)+((p2hat*(1-p2hat))/n))
    u=deltahat+z*sqrt(((p1hat*(1-p1hat))/m)+((p2hat*(1-p2hat))/n))
    
    
  }else if(method=="Agresti"){
    
    
    magr=m+2
    nagr=n+2
    p1agre=(x+1)/magr
    p2agre=(y+1)/nagr
    
    deltaagre=p1agre-p2agre
    l=deltaagre-z*sqrt((p1agre*(1-p1agre))/magr+(p2agre*(1-p2agre))/nagr)
    u=deltaagre+z*sqrt((p1agre*(1-p1agre))/magr+(p2agre*(1-p2agre))/nagr)
    
    
  }else if(method=="Newcombe"){
    
    p1h=x/m
    u1=min(1,(2*p1h+z2/m+sqrt(((2*p1h+z2/m)^2)-4*(p1h^2)*(1+(z2/m))))/(2*(1+(z2/m))))
    l1=max(0,(2*p1h+z2/m-sqrt(((2*p1h+z2/m)^2)-4*(p1h^2)*(1+(z2/m))))/(2*(1+(z2/m))))
    cbind(l1,u1)
    
    p2h=y/n
    u2=min(1,(2*p2h+z2/n+sqrt(((2*p2h+z2/n)^2)-4*(p2h^2)*(1+(z2/n))))/(2*(1+(z2/n))))
    l2=max(0,(2*p2h+z2/n-sqrt(((2*p2h+z2/n)^2)-4*(p2h^2)*(1+(z2/n))))/(2*(1+(z2/n))))
    cbind(l2,u2)
    
    deltah=p1h-p2h
    l=deltah-z*sqrt((l1*(1-l1))/m+(u2*(1-u2))/n)
    u=deltah+z*sqrt((u1*(1-u1))/m+(l2*(1-l2))/n)
    
    
  }else if(method=="MN"){
    ciMN=mndiffci(x,m,y,n)
    l=ciMN[1]
    u=ciMN[2]
    
  }
  cbind(l,u)
}



#方法一:模擬
figmcp=function(m,n,method){
  
  x=c(0:m)
  y=c(0:n)
  z=qnorm(0.975)
  
  ff=function(p2){
    
    
    p1=delta+p2
    
    z=qnorm(0.975)
    z2=z^2
    
    cp=matrix(0,length(x),length(y))
    for(i in 1:length(x)){
      for(j in 1:length(y)){
        
        ci=finterval(m,n,x[i],y[j],method)
        l=ci[1,1]
        u=ci[1,2]
        
        if(delta>=l&delta<=u){
          k=(choose(m,x[i])*(p1^x[i])*((1-p1)^(m-x[i])))*(choose(n,y[j])*(p2^y[j])*((1-p2)^(n-y[j])))
          
        }else{
          k=0
        }
        
        cp[i,j]=k
        CP=sum(c(cp))
        
        
        
      }
      
      
    }
    cp
    CP
    
  }
  
  
  kg=seq(max(0,-delta),min(1-delta,1), length.out = 1000)
  
  KG=c()
  for(i in 1:length(kg)){
    
    KG[i]=ff(kg[i])
    
  }
  min(KG)
  
  
}




#方法二:端點
mymcp=function(m,n,method){
  
  x=c(0:m)
  y=c(0:n)
  z=qnorm(0.975)
  
  ff=function(p2){
    
    
    p1=delta+p2
    
    z=qnorm(0.975)
    z2=z^2
    
    cp=matrix(0,length(x),length(y))
    for(i in 1:length(x)){
      for(j in 1:length(y)){
        
        ci=finterval(m,n,x[i],y[j],method)
        l=ci[1,1]
        u=ci[1,2]
        
        if(delta>=l&delta<=u){
          k=(choose(m,x[i])*(p1^x[i])*((1-p1)^(m-x[i])))*(choose(n,y[j])*(p2^y[j])*((1-p2)^(n-y[j])))
          
        }else{
          k=0
        }
        
        cp[i,j]=k
        CP=sum(c(cp))
        
        
        
      }
      
      
    }
    cp
    CP
    
  }
  
  cimaL=matrix(NA,length(x),length(y))
  cimaU=matrix(NA,length(x),length(y))
  for(i in 1:length(x)){
    for(j in 1:length(y)){
      
      ci=finterval(m,n,x[i],y[j],method)
      l=ci[1,1]
      u=ci[1,2]
      
      cimaL[i,j]=l
      cimaU[i,j]=u
      
    }
    
    
  }
  
  
  include=matrix(NA,length(x)*length(y),2)
  cont=0
  for (i in 1:length(x)) {
    for (j in 1:length(y)) {
      if(delta>=cimaL[i,j]&delta<=cimaU[i,j]){
        cont=cont+1
        include[cont,1]=x[i]
        include[cont,2]=y[j]
      }
    }
    
  }
  
  xx=c()
  yy=c()
  for(i in 1:length(include[,1])){
    if(is.na(include[i,1])==F){
      xx[i]=include[i,1]
      yy[i]=include[i,2]
    }
  }
  
  sum=0
  df=function(p2){
    for(t in 1:length(xx)){
      d=xx[t]*((delta+p2)^(xx[t]-1))*((1-delta-p2)^(m-xx[t]))*(p2^yy[t])*((1-p2)^(n-yy[t]))-
        ((delta+p2)^xx[t])*(m-xx[t])*((1-delta-p2)^(m-xx[t]-1))*(p2^yy[t])*((1-p2)^(n-yy[t]))+
        ((delta+p2)^xx[t])*((1-delta-p2)^(m-xx[t]))*yy[t]*(p2^(yy[t]-1))*((1-p2)^(n-yy[t]))-
        ((delta+p2)^xx[t])*((1-delta-p2)^(m-xx[t]))*(p2^yy[t])*(n-yy[t])*((1-p2)^(n-yy[t]-1))
      
      sum=sum+choose(m,xx[t])*choose(n,yy[t])*d
    }
    sum
  }
  
  p2test=seq(max(0,-delta),min(1-delta,1),0.001)
  
  dd=c()
  for(i in 1:(length(p2test)-1)){
    kd <- tryCatch({
      # 執行您的操作
      # 在這裡可能會導致NA值的操作
      uniroot(df,c(p2test[i],p2test[i+1]))$root
    }, error = function(e) {
      NA  # 錯誤發生時回傳NA
    })
    dd[i]=kd
  }
  
  del=c(dd,max(0,-delta),min(1-delta,1))
  del=sort(del)
  del
  
  
  cp=c()
  for (i in 1:length(del)) {
    cp[i]=ff(del[i])
    
  }
  mcp=min(cp)
  mcp
  
}



start.time=Sys.time()

kkk=c("Wald","Jeffreys","Agresti","Newcombe","MN")

num=c(70,90)

fig=matrix(NA,length(num),length(kkk))
for(i in 1:length(kkk)){
  for(j in 1:length(num)){
    
    fig[j,i]=figmcp(num[j],num[j],kkk[i])
  }
}

time1=Sys.time()


my=matrix(NA,length(num),length(kkk))
for(i in 1:length(kkk)){
  for(j in 1:length(num)){
    
    my[j,i]=mymcp(num[j],num[j],kkk[i])
  }
}

# m=20
# p2=0.5
# mymcp(20,"Wald")


end.time=Sys.time()
end.time-start.time



ans=matrix(NA,length(num),(length(kkk)*2))
dimnames(ans) <- list(c("70","90"),
                      c("Wald1","Wald2",
                        "Jeffreys1","Jeffreys2",
                        "Agresti1","Agresti2",
                        "Newcombe1","Newcombe2","MN1","MN2"))



ans[,1]=fig[,1]
ans[,2]=my[,1]
ans[,3]=fig[,2]
ans[,4]=my[,2]
ans[,5]=fig[,3]
ans[,6]=my[,3]
ans[,7]=fig[,4]
ans[,8]=my[,4]
ans[,9]=fig[,5]
ans[,10]=my[,5]
ans

ans[,1]>=ans[,2]

