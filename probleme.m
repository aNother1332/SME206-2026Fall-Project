c=3e8;
fc=2.253e9;
B=178e6;
Tc=1/65;
Fs=50e3; 

Nd=128;
K=B/Tc;
Nr=floor(Fs*Tc);
x1=zeros(Nd,Nr);
x2=zeros(Nd,Nr);

M=4;
R0=[30,40,50,60];
Vr=[1,1.5,2,2];
theta=[15,30,45,60];
d=0.5*c/fc;
for M=1:M
    for m=1:Nd
        n=1:Nr;
        t=n/Fs;
        t_total=Tc*(m-1)+t;

        phi_t=2*pi*(fc*t+K/2*t.^2);

        R=R0(M)+Vr(M)*t_total;
        tau1=2*R/c;
        tau2=(2*R-d*sind(theta(M)))/c;

        phi_r1=2*pi*(fc*(t-tau1)+K/2*(t-tau1).^2);
        phi_r2=2*pi*(fc*(t-tau2)+K/2*(t-tau2).^2);

        x1(m,:)=x1(m,:)+0.5*cos(phi_t-phi_r1);
        x2(m,:)=x2(m,:)+0.5*cos(phi_t-phi_r2);
    end
end

Z1=fft2(x1);
Z2=fft2(x2);

Z1=Z1(:,2:ceil(Nr/2));
Z2=Z2(:,2:ceil(Nr/2));
Z1=fftshift(Z1,1);
Z2=fftshift(Z2,1);
Z1_abs=abs(Z1);

wh=(1:ceil(Nr/2)-1)*2*pi/Nr;
wv=(-Nd/2:Nd/2-1)*2*pi/Nd;

for j=1:M
    [~,index]=max(Z1_abs(:));
    [k,l]=ind2sub(size(Z1_abs),index);

    wh_1=wh(l);
    wv_1=wv(k);

    R=c*Fs*wh_1/(4*pi*K);
    v=c*wv_1/(4*pi*fc*Tc);

    phi1=angle(Z1(k,l));
    phi2=angle(Z2(k,l));
    delta=phi1-phi2;
    if delta>pi
        delta=delta-2*pi;
    elseif delta<-pi
        delta=delta+2*pi;
    end
    thetaout=asind(delta/pi);

    Z1_abs(k-2:k+2,l-2:l+2)=0;

    disp(thetaout);

end