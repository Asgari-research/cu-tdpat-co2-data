
[xData, yData]=prepareCurveData(P1,N1);

% Set up fittype and options.
ft = fittype( 'a*b*x/(1+b*x)+c*d*x/(1+d*x)+e*f*x/(1+f*x)', 'independent', 'x', 'dependent', 'y' );
opts = fitoptions( 'Method', 'NonlinearLeastSquares' );
opts.DiffMaxChange = 0.05;
opts.Display = 'Off';
opts.Lower = [0.58    0.0034      0.30       0       20.95       0];
opts.Upper = [0.62    0.0062      0.31       7.956e-5     21.05     Inf];
opts.MaxFunEvals = 6000; 
opts.Robust = 'Bisquare';
opts.StartPoint = [0.62  0.0022   0.32   1e-4    28   2e-6];

% Fit model to data.
[fitresult, gof] = fit( xData, yData, ft, opts );

% Plot fit with data.
figure( 'Name', 'untitled fit 1' );
h = plot( fitresult, xData, yData );
legend( h, 'N1 vs. P1', 'untitled fit 1', 'Location', 'NorthEast' );
% Label axes
xlabel P1
ylabel N1
grid on

A1=coeffvalues(fitresult);
a(1)=A1(1);
b(1)=A1(2);
c(1)=A1(3);
d(1)=A1(4);
e(1)=A1(5);
f(1)=A1(6);

Rsq(1)=gof.rsquare;
AdjRsquare(1)=gof.adjrsquare;
dfe(1)=gof.dfe;
rsme(1)=gof.rmse;

[xData, yData]=prepareCurveData(P2,N2);

% Set up fittype and options.
ft = fittype( 'a*b*x/(1+b*x)+c*d*x/(1+d*x)+e*f*x/(1+f*x)', 'independent', 'x', 'dependent', 'y' );
opts = fitoptions( 'Method', 'NonlinearLeastSquares' );
opts.DiffMaxChange = 0.05;
opts.Display = 'Off';
opts.Lower = [0.61    0.0017    0.31   1.5e-5   20.95     0];
opts.Upper = [0.62    Inf       0.32   4.322e-5    21.05   Inf];
opts.Robust = 'Bisquare';
opts.StartPoint = [0.62  0.0022   0.32   1e-4    28   2e-6];

% Fit model to data.
[fitresult, gof] = fit( xData, yData, ft, opts );

Rsq(2)=gof.rsquare;
AdjRsquare(2)=gof.adjrsquare;
dfe(2)=gof.dfe;
rsme(2)=gof.rmse;

% Plot fit with data.
figure( 'Name', 'untitled fit 1' );
h = plot( fitresult, xData, yData );
legend( h, 'N2 vs. P2', 'untitled fit 1', 'Location', 'NorthEast' );
% Label axes
xlabel P2
ylabel N2
grid on

A2=coeffvalues(fitresult);
a(2)=A2(1);
b(2)=A2(2);
c(2)=A2(3);
d(2)=A2(4);
e(2)=A2(5);
f(2)=A2(6);

[xData, yData]=prepareCurveData(P3,N3);

% Set up fittype and options.
ft = fittype( 'a*b*x/(1+b*x)+c*d*x/(1+d*x)+e*f*x/(1+f*x)', 'independent', 'x', 'dependent', 'y' );
opts = fitoptions( 'Method', 'NonlinearLeastSquares' );
opts.DiffMaxChange = 0.05;
opts.Display = 'Off';
opts.Lower = [0.62   9e-4     0.31      2.467e-5     20.95     2.5215e-6];
opts.Upper = [0.63   Inf      0.33      2.9e-5     20.96   Inf];
opts.MaxFunEvals = 6000;
opts.Robust = 'Bisquare';
opts.StartPoint = [0.62  0.0022   0.32   1e-4    28   2e-6];
% Fit model to data.
[fitresult, gof] = fit( xData, yData, ft, opts );

Rsq(3)=gof.rsquare;
AdjRsquare(3)=gof.adjrsquare;
dfe(3)=gof.dfe;
rsme(3)=gof.rmse;

% Plot fit with data.
figure( 'Name', 'untitled fit 1' );
h = plot( fitresult, xData, yData );
legend( h, 'N3 vs. P3', 'untitled fit 1', 'Location', 'NorthEast' );
% Label axes
xlabel P3
ylabel N3
grid on

A3=coeffvalues(fitresult);
a(3)=A3(1);
b(3)=A3(2);
c(3)=A3(3);
d(3)=A3(4);
e(3)=A3(5);
f(3)=A3(6);

% T1=str2num(T1);
% T2=str2num(T2);
% T3=str2num(T3);

Temp(1)=T1;
Temp(2)=T2;
Temp(3)=T3;

lengthb=length(b);

for i=1:length(b)
    Lnb(i)=log(b(i));
    Tinv(i)=1/Temp(i);
    Lnd(i)=log(d(i));
    Lnf(i)=log(f(i));

end

qsata=a(2);
qsatb=c(2);
qsatc=e(2);
mdl=LinearModel.fit(Tinv,Lnb);
aa=mdl.Coefficients(2,1);
aaa=mdl.Coefficients(1,1);
slopea=aa.Estimate(1);
Intercepta=aaa.Estimate(1);
b0a=exp(Intercepta); 
R=8.3144598;
Ea=R*slopea;
Sa=R*Intercepta;
RsqEa=mdl.Rsquared.ordinary(1);

mdl=LinearModel.fit(Tinv,Lnd);
aa2=mdl.Coefficients(2,1);
aaa2=mdl.Coefficients(1,1);
slopeb=aa2.Estimate(1);
Interceptb=aaa2.Estimate(1);
b0b=exp(Interceptb);
R=8.3144598;
Eb=R*slopeb;
Sb=R*Interceptb;
RsqEb=mdl.Rsquared.ordinary(1);


mdl=LinearModel.fit(Tinv,Lnf);
aa3=mdl.Coefficients(2,1);
aaa3=mdl.Coefficients(1,1);
slopeb=aa3.Estimate(1);
Interceptc=aaa3.Estimate(1);
b0c=exp(Interceptc);
R=8.3144598;
Ec=R*slopeb;
Sc=R*Interceptc;
RsqEc=mdl.Rsquared.ordinary(1);



Nmax(1)=max(N1);
Nmax(2)=max(N2);
Nmax(3)=max(N3);

Nmaxtot=min(Nmax);
steps=10000;
interval=Nmaxtot/steps;
% 
% ba=b(2);
% bb=d(2);
% i=0;
% for q=0:interval:Nmaxtot
%     i=i+1;
%     T=T2;
%     qload(i)=q;
%     babb(i)=b0a*b0b*exp((Ea+Eb)/(R*T));
%     rondbabb(i)=-b0a*b0b*exp((Ea+Eb)/(R*T))*((Ea+Eb)/(R*T^2));
%     rondba(i)=-b0a*exp((Ea)/(R*T))*((Ea)/(R*T^2));
%     rondbb(i)=-b0b*exp((Eb)/(R*T))*((Eb)/(R*T^2));
%     
%     alpha(i)=(qsata+qsatb-q)*ba*bb;
%     beta(i)=(qsata-q)*ba+(qsatb-q)*bb;
%     
%     rondalpha(i)=(qsata+qsatb-q)*rondbabb(i);
%     rondbeta(i)=(qsata-q)*rondba(i)+(qsatb-q)*rondbb(i);
%     rondlnp(i)=(1/(sqrt(beta(i)^2+4*alpha(i)*q)-beta(i))*(1/(2*sqrt(beta(i)^2+4*alpha(i)*q))*(2*beta(i)*rondbeta(i)+4*q*rondalpha(i))-rondbeta(i)))-1/alpha(i)*rondalpha(i);
%    Q(i)=R*T^2*rondlnp(i); 
% end

i=0;
% Nstart=Nmaxtot/interval;

for n=interval:interval:Nmaxtot
i=i+1;

    x0=n/Nmax(1)*100000;
    
    
    
for jk=1:1:3
    nstep(1)=n/Nmax(1);
end

p1expected=10*nstep(1)*100000;
    
    %283K
%     AA=a(1);
%     BB=b(1);
% CC=c(1);
% DD=d(1);
% alpha(i)=(AA+CC-n)*BB*DD;
% beta(i)=(AA-n)*BB+(CC-n)*DD;
% p(1)=(-beta(i)+sqrt(beta(i)^2+4*alpha(i)*n))/(2*alpha(i));

AAA1(1)=(a(1)*b(1)*d(1)*f(1)+c(1)*d(1)*b(1)*f(1)+e(1)*f(1)*b(1)*d(1)-n*b(1)*d(1)*f(1));
AAA1(2)=(a(1)*b(1)*d(1)+a(1)*b(1)*f(1)+c(1)*d(1)*b(1)+c(1)*d(1)*f(1)+e(1)*f(1)*b(1)+e(1)*f(1)*d(1)-n*f(1)*d(1)-n*b(1)*d(1)-n*b(1)*f(1));
AAA1(3)=(a(1)*b(1)+c(1)*d(1)+e(1)*f(1)-n*b(1)-n*d(1)-n*f(1));
AAA1(4)=-n;

r1=roots(AAA1);

if i==7489
    bbbbbb=2;
end

for kkjj=1:1:3
    pc=0;
    ttff= isreal(r1(kkjj));
    if 0<r1(kkjj)  &&  r1(kkjj)<p1expected  &&  ttff==1
        p(1)=r1(kkjj);
        pc=1;
    end
end

if pc==0
    p1expected=p1expected*10;
    for kkjj=1:1:3
    ttff= isreal(r1(kkjj));
    if 0<r1(kkjj)  &&  r1(kkjj)<p1expected  &&  ttff==1
        p(1)=r1(kkjj);
        pc=1;
    end
    end
end

if pc==0
    p1expected=p1expected*10;
    for kkjj=1:1:3
    ttff= isreal(r1(kkjj));
    if 0<r1(kkjj)  &&  r1(kkjj)<p1expected  &&  ttff==1
        p(1)=r1(kkjj);
        pc=1;
    end
    end
end


    %298K
    
%       x0=n/Nmax(2)*100000;
%     AA=a(2);
% BB=b(2);
% CC=c(2);
% DD=d(2);    
% alpha(i)=(AA+CC-n)*BB*DD;
% beta(i)=(AA-n)*BB+(CC-n)*DD;
% p(2)=(-beta(i)+sqrt(beta(i)^2+4*alpha(i)*n))/(2*alpha(i));
%313K
%   x0=n/Nmax(3)*100000;


AAA2(1)=(a(2)*b(2)*d(2)*f(2)+c(2)*d(2)*b(2)*f(2)+e(2)*f(2)*b(2)*d(2)-n*b(2)*d(2)*f(2));
AAA2(2)=(a(2)*b(2)*d(2)+a(2)*b(2)*f(2)+c(2)*d(2)*b(2)+c(2)*d(2)*f(2)+e(2)*f(2)*b(2)+e(2)*f(2)*d(2)-n*f(2)*d(2)-n*b(2)*d(2)-n*b(2)*f(2));
AAA2(3)=(a(2)*b(2)+c(2)*d(2)+e(2)*f(2)-n*b(2)-n*d(2)-n*f(2));
AAA2(4)=-n;

r2=roots(AAA2);


for kkjj=1:1:3
    pc=0;
    ttff= isreal(r2(kkjj));
    if 0<r2(kkjj)  &&  r2(kkjj)<p1expected  &&  ttff==1
        p(2)=r2(kkjj);
        pc=1;
    end
end

if pc==0
    p1expected=p1expected*10;
    for kkjj=1:1:3
    ttff= isreal(r2(kkjj));
    if 0<r2(kkjj)  &&  r2(kkjj)<p1expected  &&  ttff==1
        p(2)=r2(kkjj);
        pc=1;
    end
    end
end

if pc==0
    p1expected=p1expected*10;
    for kkjj=1:1:3
    ttff= isreal(r2(kkjj));
    if 0<r2(kkjj)  &&  r2(kkjj)<p1expected  &&  ttff==1
        p(2)=r2(kkjj);
        pc=1;
    end
    end
end



% AA=a(3);
% BB=b(3);
% CC=c(3);
% DD=d(3);
% alpha(i)=(AA+CC-n)*BB*DD;
% beta(i)=(AA-n)*BB+(CC-n)*DD;
% p(3)=(-beta(i)+sqrt(beta(i)^2+4*alpha(i)*n))/(2*alpha(i));


AAA3(1)=(a(3)*b(3)*d(3)*f(3)+c(3)*d(3)*b(3)*f(3)+e(3)*f(3)*b(3)*d(3)-n*b(3)*d(3)*f(3));
AAA3(2)=(a(3)*b(3)*d(3)+a(3)*b(3)*f(3)+c(3)*d(3)*b(3)+c(3)*d(3)*f(3)+e(3)*f(3)*b(3)+e(3)*f(3)*d(3)-n*f(3)*d(3)-n*b(3)*d(3)-n*b(3)*f(3));
AAA3(3)=(a(3)*b(3)+c(3)*d(3)+e(3)*f(3)-n*b(3)-n*d(3)-n*f(3));
AAA3(4)=-n;

r3=roots(AAA3);



for kkjj=1:1:3
    pc=0;
    ttff= isreal(r3(kkjj));
    if 0<r3(kkjj)  &&  r3(kkjj)<p1expected  &&  ttff==1
        p(3)=r3(kkjj);
        pc=1;
    end
end

if pc==0
 
    p1expected=p1expected*10;
    for kkjj=1:1:3
    ttff= isreal(r3(kkjj));
    if 0<r3(kkjj)  &&  r3(kkjj)<p1expected  &&  ttff==1
        p(3)=r3(kkjj);
        pc=1;
    end
    end
end

if pc==0
    p1expected=p1expected*10;
    for kkjj=1:1:3
    ttff= isreal(r3(kkjj));
    if 0<r3(kkjj)  &&  r3(kkjj)<p1expected  &&  ttff==1
        p(3)=r3(kkjj);
        pc=1;
    end
    end
end



% Finish
T(1)=T1;
T(2)=T2;
T(3)=T3;


Tinv(1)=1/T(1);
Tinv(2)=1/T(2);
Tinv(3)=1/T(3);
p(1)=p(1);
p(2)=p(2);
p(3)=p(3);

PPP(i,1)=p(1);
PPP(i,2)=p(2);
PPP(i,3)=p(2);

lnPPP(i,1)=log(p(1));
lnPPP(i,2)=log(p(2));
lnPPP(i,3)=log(p(3));

lnP(1)=log(p(1));
lnP(2)=log(p(2));
lnP(3)=log(p(3));
mdl=LinearModel.fit(Tinv,lnP);
aa=mdl.Coefficients(2,1);
rsquared2(i)=mdl.Rsquared.ordinary;
slope(i)=aa.Estimate(1);
R=8.3144598;
Q(i)=-R*slope(i);
nn(i)=n;
pp(i,:)=p;
lnpp(i,:)=lnP;
Tinvv(i,:)=Tinv;

qload(i)=n;
    


end
rsquaredav=mean2(rsquared2);
Q=Q/1000;
figure
plot(nn,Q)



% 
% figure 
% plot(qload,Q);



A={'qsata','b0a','Eba','Sa','qsatb','b0b','Ebb','Sb','qsatc','b0c','Ebc','Sc'};

    A{2,1}=qsata;
    A{2,2}=b0a;
    A{2,3}=Ea;
    A{2,4}=Sa;
    A{2,5}=qsatb;
    A{2,6}=b0b;
    A{2,7}=Eb;
    A{2,8}=Sb;
    A{2,9}=qsatc;
    A{2,10}=b0c;
    A{2,11}=Ec;
    A{2,12}=Sc;
    
 
    
    
filename='dualsitemodelparameters.xlsx';
xlswrite(filename,A);




clear A



A={'qsat1','b1','qsat2','b2','qsat3','b3'};

    A{2,1}=A1(1);
    A{2,2}=A1(2);
    A{2,3}=A1(3);
    A{2,4}=A1(4);
    A{2,5}=A1(5);
    A{2,6}=A1(6);
    
filename='dualsitemodelpar278.xlsx';
xlswrite(filename,A);

clear A


A={'qsat1','b1','qsat2','b2','qsat3','b3'};

    A{2,1}=A2(1);
    A{2,2}=A2(2);
    A{2,3}=A2(3);
    A{2,4}=A2(4);
    A{2,5}=A2(5);
    A{2,6}=A2(6);

    
filename='dualsitemodelpar288.xlsx';
xlswrite(filename,A);

clear A


A={'qsat1','b1','qsat2','b2','qsat3','b3'};

    A{2,1}=A3(1);
    A{2,2}=A3(2);
    A{2,3}=A3(3);
    A{2,4}=A3(4);
    A{2,5}=A3(5);
    A{2,6}=A3(6);

    
filename='dualsitemodelpar298.xlsx';
xlswrite(filename,A);








Lengthiso=length(Q);
B={'loading','Isosteric Heat'};
for i=1:Lengthiso
   B{i+1,1}=qload(1,i);
      B{i+1,2}=Q(1,i);

end
 
    
    
filename='IsostericHeat.xlsx';
xlswrite(filename,B);


C{1,2}='a';
C{1,3}='b';
C{1,4}='c';
C{1,5}='d';
C{2,1}='288K';
C{3,1}='298K';
C{4,1}='308K';
for i=1:3
    C{i+1,2}=a(i);
    C{i+1,3}=b(i);
    C{i+1,4}=c(i);
    C{i+1,5}=d(i);
end

filename='dualsiteparameters.xlsx';
xlswrite(filename,C);