m=3
n=2
x=c(0:m)
y=c(0:n)
z=qnorm(0.975)
method="Newcombe"
ff=function(p2,delta){
  
  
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
hff=Vectorize(ff)

p2=seq(0,1,0.01)
delta=seq(-1,1,0.01)

start.time=Sys.time()
cp=outer(p2,delta,hff)
persp(p2,delta,cp,theta=45,phi=30)
end.time=Sys.time()

end.time-start.time
