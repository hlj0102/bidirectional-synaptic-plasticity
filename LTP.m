function []=LTP()

h=0.1;
t1=600000;t2=1000;t3=11000;t4=12000;t5=3600000;
ts1=t1+t2;ts2=t1+t3;ts3=t1+t4;tfinal=t1+t4+t5;

uu=0.0022;tauG=3;
Cm=0.5;gL=0.02;VCa=120;VL=-70;gNMDA=0.000327;
bA=0.000000001;lambda=0.00005;KA=7;dA=0.001;
sigmaA=1.1;epsilonA=0.19;sigmaN=0.072;epsilonN=0.0066;
bCa=0.0000065;theta=460;tauCa=1000;
K1=1.2;K2=2.2;K3=9;K4=1.7;K5=3;K6=1.4;K7=0.2;K8=4.2;K9=0.68;K10=0.7;Kp=1;Kg=0.4;
alpha=0.0019;beta=0.0001;gamma=0.000008;delta=0.00029;omega=0.00045;rho=0.00032;b1=0.00003;b2=0.00001;
d1=0.0005;d2=0.00005;d3=0.00043;d4=0.0001;d5=0.0005;r1=0.00016;r2=0.0018;
n1=2;n2=1;n3=2;n4=1;n5=1;n6=2;n7=4;n8=2;n9=4;n10=1;

A0=importdata('X0.dat');
t=0;Vm=A0(2);G=A0(3);gAMPA=A0(4);sa=A0(5);sn=A0(6);CaM=A0(7);pT286=A0(8);GluN=A0(9);pT305=A0(10);CaMK=A0(11);Ca=A0(12);

for i=1:tfinal/h
    current_time = i * h;
    if current_time<=t1
        Gf=G-h*G/3;        
        elseif current_time<=ts1
            if mod(current_time,10)==0
                Gf=G-h*G/tauG+uu;
            else
                    Gf=G-h*G/tauG;
            end
            elseif current_time<=ts2
                Gf=G-h*G/3;
            elseif current_time<=ts3
                    if mod(current_time,10)==0
                        Gf=G-h*G/tauG+uu;
                    else
                            Gf=G-h*G/tauG;
                    end
    
    else
        Gf=G-h*G/3;
    end

    CaMf=CaM+h*(b1+rho*Ca+alpha*(pT286^n1/(K1^n1+pT286^n1))*(1/(K2^n2+pT305^n2))-d1*CaM);
    pT286f=pT286+h*(beta*(GluN^n3/(K3^n3+GluN^n3))*(1/(K4^n4+pT305^n4))+delta*(CaM^n5/(K5^n5+CaM^n5))-d2*pT286);
    GluNf=GluN+h*(gamma*(pT286^n6/(K6^n6+pT286^n6))*(1/(K7^n7+pT305^n7))-d3*GluN);
    pT305f=pT305+h*(omega*(pT286^n8/(K8^n8+pT286^n8))*(1/(K9^n9+CaM^n9))*(1/(K10^n10+GluN^n10))-d4*pT305);
    CaMKf=CaMK+h*(b2+r1*(pT286/(Kp+pT286))+r2*(GluN/(Kg+GluN))-d5*CaMK);
    snf=sn+h*(sigmaA*G*(1-sn)-epsilonA*sn);
    saf=sa+h*(sigmaN*G*(1-sa)-epsilonN*sa);
    gAMPAf=gAMPA+h*(bA+lambda*(CaMK/(KA+CaMK))-dA*gAMPA);
    IAMPA=gAMPA*sa*Vm;
    INMDA=gNMDA*sn*Vm/(1+exp(-0.062*Vm)/3.57);
    Vmf=Vm+h*(-gL*(Vm-VL)-IAMPA-INMDA)/Cm;
    Caf=Ca+h*(bCa-theta*gNMDA*sn*(Vm-VCa)/(1+exp(-0.062*Vm)/3.57)-Ca/tauCa);
    EPSC=IAMPA+INMDA;
                   
    t=t+h;
    G=Gf;Vm=Vmf;gAMPA=gAMPAf;sa=saf;sn=snf;CaM=CaMf;pT286=pT286f;GluN=GluNf;pT305=pT305f;CaMK=CaMKf;
    Ca=Caf;
end

AT=[t Vm G gAMPA sa sn CaM pT286 GluN pT305 CaMK Ca];
save XP3600s.dat AT '-ascii';





            
