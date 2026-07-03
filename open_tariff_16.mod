clc; close all;
var y,ys,c,cs,i,is,h,hs,k,ks,x,xs,xd,xds,xf,xfs,mc,mcs, w, ws, Rk, Rks,
    px,pxs,rer,infl,infls,dpx,dpxs,de,R,Rs,pn,pns,pd,pds,dp,dps,
    lambda,lambdas,q,qs,a,as,g,gs,tau,taus;
varexo ea,eas,eg,egs,etau,etaus,epsr,epsrs;
parameters  beta1,beta2,sigma1,sigma2,nu1,nu2,psi1, psi2,
            epsilon1,  epsilon2, omega1,omega2,rho1,rho2,
            alpha1,alpha2, delta1,delta2,theta1,theta2, phik1, phik2,
            rhor1, rhor2, ap1,ap2,ay1,ay2,yss1,yss2,inflss1,inflss2,Rss1,Rss2,
            rhoa, rhoa1,  rhoas, rhoas1,rhog1,rhog2,gss1,gss2,        
            rhotau1,rhotau2;
beta1    = 0.99;   beta2    = 0.99;   
sigma1   = 3.00;   sigma2   = 3;  
nu1      = 0.100;  nu2      = 0.100;   
delta1   = 0.025;  delta2   = 0.025;    
theta1   = 4.50;   theta2   = 4.50; 
gsy1     = 0.3;    gsy2     = 0.2;    
hss1     = 1.05/3; hss2    = 1/3;  
omega1   = 0.6;    omega2   = 0.65; 
rho1     = 1/3;    rho2     = 1/3; 
phik1    = 1.2;    phik2    = 1; 
epsilon1 = 1-1/3;  epsilon2      = 1-1/4;    
rhor1    = 0.7;    rhor2      = 0.7; 
ap1      = 1.7;    ap2      = 1.500;    
ay1      = 0.15;   ay2      = 0.125;
rhoa     = 0.8;    rhoa1     = 0.1;
rhoas    = 0.7;    rhoas1    = 0.05;
rhog1    = 0.8;    rhog2     = 0.9; 
rhotau1  = 0.7;    rhotau2   = 0.8;
alpha1   = 0.3;    alpha2= 0.3;

% Steady State
mcss1    = (theta1-1)/theta1;   mcss2= (theta2-1)/theta2;
pxss1= 1;                       pxss2= 1;
Rkss1=1/beta1-(1-delta1);       Rkss2=1/beta2-(1-delta2);
kss1= hss1*(Rkss1/alpha1/mcss1)^(1/(alpha1-1));kss2= hss2*(Rkss2/alpha2/mcss2)^(1/(alpha2-1));
xss1=kss1^alpha1*hss1^(1-alpha1); xss2=kss2^alpha2*hss2^(1-alpha2); 
wss1=(1-alpha1)*pxss1*mcss1*xss1/hss1;    wss2=(1-alpha2)*pxss2*mcss2*xss2/hss2; 
inflss1  = 1;                     inflss2= 1;  
Rss1     = inflss1/beta1;         Rss2= inflss2/beta2;
iss1=delta1*kss1;                 iss2=delta2*kss2;
Coef = [omega1 1-omega2; 1-omega1 omega2];
nvec = inv(Coef)*[xss1; xss2];
yss1=nvec(1,1);               yss2=nvec(2,1);
gss1=gsy1*yss1;               gss2=gsy2*yss2;
css1=yss1-iss1-gss1;          css2=yss2-iss2-gss2;
lambdass1= css1^(-sigma1);         lambdass2= css2^(-sigma2);
psi1=lambdass1*wss1/(hss1^nu1);    psi2=lambdass2*wss2/(hss2^nu2);
pnss1=lambdass1*xss1/(1-beta1*epsilon1); pnss2 = lambdass2*xss2/(1-beta2*epsilon2);
pdss1= pnss1;                            pdss2= pnss2;

% Description of the model (In log terms)
model;
    % Consumption Decision
    -sigma1*c=lambda;
    -sigma2*cs=lambdas;
    % Labor supply
    log(psi1)+nu1*h=lambda+w;
    log(psi2)+nu2*hs=lambdas+ws; 
    % Investment decision
    exp(lambda)=exp(q)*(1-phik1*(exp(i-k(-1))-delta1));
    exp(lambdas)=exp(qs)*(1-phik2*(exp(is-ks(-1))-delta2));
    % Tobin's Q
    exp(q)=beta1*exp(lambda(+1)+Rk(+1))+beta1*exp(q(+1))*(1-delta1+0.5*phik1*(exp(2*(i(+1)-k))-delta1*delta1));
    exp(qs)=beta2*exp(lambdas(+1)+Rks(+1))+beta2*exp(qs(+1))*(1-delta2+0.5*phik2*(exp(2*(is(+1)-ks))-delta2*delta2));
    % Saving decision
    lambda=log(beta1)+R+lambda(+1)-infl(+1);
    R=Rs+de(+1);
    % Risk sharing
    lambda=lambdas-rer;
    % Capital accumulation
    exp(k) =(1-delta1)*exp(k(-1))+exp(i)-0.5*phik1*(exp(i-k(-1))-delta1)^2*exp(k);
    exp(ks)=(1-delta2)*exp(ks(-1))+exp(is)-0.5*phik2*(exp(is-ks(-1))-delta2)^2*exp(ks);
    % Absorbtion
    exp(y)=exp(c)+exp(i)+exp(g);
    exp(ys)=exp(cs)+exp(is)+exp(gs);
    % Production function
    dp+x=a+alpha1*k(-1)+(1-alpha1)*h+log(1-tau);
    dps+xs=as+alpha2*ks(-1)+(1-alpha2)*hs+log(1-taus);
    % Good market clearing
    exp(x)=exp(xd)+exp(xds);
    exp(xs)=exp(xf)+exp(xfs);
    % Demand for goods
    xd=px/(rho1-1)+y+log(omega1);
    xds=(px-rer)/(rho2-1)+ys+log(1-omega2);
    xf=(pxs+rer)/(rho1-1)+y+log(1-omega1);
    xfs=pxs/(rho2-1)+ys+log(omega2);
    w=log(1-alpha1)+px+mc+x-h; 
    ws=log(1-alpha2)+pxs+mcs+xs-hs; 
    Rk=log(alpha1)+px+mc+x-k(-1); 
    Rks=log(alpha2)+pxs+mcs+xs-ks(-1); 
    % Price setting
    exp(pn)=(theta1/(theta1-1))*exp(lambda+mc+theta1*px+x)+beta1*epsilon1*exp(pn(+1)+theta1*infl(+1));
    exp(pns)=(theta2/(theta2-1))*exp(lambdas+mcs+theta2*pxs+xs)+beta2*epsilon2*exp(pns(+1)+theta2*infls(+1));
    exp(pd)=exp(lambda+theta1*px+x)+beta1*epsilon1*exp(pd(+1)+(theta1-1)*infl(+1));
    exp(pds)=exp(lambdas+theta2*pxs+xs)+beta2*epsilon2*exp(pds(+1)+(theta2-1)*infls(+1));
    exp((1-theta1)*px)=epsilon1*exp((1-theta1)*(px(-1)-infl))+(1-epsilon1)*exp((1-theta1)*(pn-pd));
    exp((1-theta2)*pxs)=epsilon2*exp((1-theta2)*(pxs(-1)-infls))+(1-epsilon2)*exp((1-theta2)*(pns-pds));
    exp(dp)=epsilon1*exp(dp(-1)+theta1*dpx)+(1-epsilon1)*exp(-theta1*(pn-pd-px));
    exp(dps)=epsilon2*exp(dps(-1)+theta2*dpxs)+(1-epsilon2)*exp(-theta2*(pns-pds-pxs));
    % Taylor rules
    R=rhor1*R(-1)+(1-rhor1)*(log(Rss1)+ap1*(infl-log(inflss1))+ay1*(y-log(yss1)))+epsr;
    Rs=rhor2*Rs(-1)+(1-rhor2)*(log(Rss2)+ap1*(infls-log(inflss2))+ay2*(ys-log(yss2)))+epsrs;
    % Aggregate prices
    1=omega1*exp(rho1*px/(rho1-1))+(1-omega1)*exp(rho1*(pxs+rer)/(rho1-1));
    1=(1-omega2)*exp(rho2*(px-rer)/(rho2-1))+omega2*exp(rho2*pxs/(rho2-1));
    px=px(-1)+dpx-infl;
    pxs=pxs(-1)+dpxs-infls; 
    % linking two conutry's inflation
    rer=rer(-1)+de+infls-infl;
    % Shocks
    a   = rhoa*a(-1)+rhoa1*as(-1)+ea;
    as  = rhoas*as(-1)+rhoas1*a(-1)+eas;
    g   = rhog1*g(-1)+(1-rhog1)*log(gss1)+eg;
    gs  = rhog2*gs(-1)+(1-rhog2)*log(gss2)+egs;
    tau = rhotau1*tau(-1)+etau;
    taus= rhotau2*taus(-1)+etaus; 
end;    
initval;
    c   = log(css1);
    cs  = log(css2);
    y   = log(yss1);
    ys  = log(yss2);
    xd  = log(omega1*yss1);     
    xds = log((1-omega2)*yss2); 
    xf  = log((1-omega1)*yss1); 
    xfs = log(omega2*yss2);     
    x   = log(xss1); //xd_ss+xds_ss
    xs  = log(xss2); //xf_ss+xfs_ss
    i   = log(iss1);
    is  = log(iss2);
    k   = log(kss1);
    ks  = log(kss2);
    h   = log(hss1);
    hs  = log(hss2);
    lambda  = log(lambdass1);
    lambdas = log(lambdass2);
    q   = log(lambdass1);
    qs  = log(lambdass2);
    g   = log(gss1);
    gs  = log(gss2);
    mc   = log(mcss1);
    mcs  = log(mcss2);
    w   = log(wss1);
    ws  = log(wss2);
    Rk   = log(Rkss1);
    Rks  = log(Rkss2);
    R   = log(Rss1);
    Rs  = log(Rss2);
    pn  = log(pnss1);
    pns = log(pnss2);
    pd  = log(pdss1);
    pds = log(pdss2);
    dp  = 0;    dps = 0;    rer = 0;    px  = 0;    pxs = 0;    dpx = 0;    dpxs= 0;    infl= 0;    infls = 0;
    de  = 0;    a   = 0;    as  = 0;    tau = 0;	taus= 0;    ea  = 0;    eas = 0;    eg  = 0;    egs = 0;
    etau= 0;    etaus= 0;
end;
steady;//(solve_algo=1);
check;
shocks;
var ea;     stderr 0;
var eg;     stderr 0;
var etau;   stderr 0;
var eas;    stderr 0;
var egs;    stderr 0;
var etaus;  stderr 0.16;
var epsr;   stderr 0;
var epsrs;  stderr 0;
end;
stoch_simul(order=1,irf=25,hp_filter=1600,conditional_variance_decomposition=[1,10,20,40],noprint,nograph) y ys i is c cs rer xds xfs xd xf infl infls R Rs;