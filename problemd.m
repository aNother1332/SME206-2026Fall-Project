c=3e8;
fc=2.253e9;
B=178e6;
Tc=1/65;
Fs=50e3; 

Nd=128;
K=B/Tc;
Nr=floor(Fs*Tc);
x1=zeros(Nd,Nr);

M=5;
R0=[5,15,25,35,45];
Vr=[1,1.3,1.6,1.9,2];
for M=1:M
for m=1:Nd
    n=1:Nr;
    t=n/Fs;
    t_total=Tc*(m-1)+t;

    phi_t=2*pi*(fc*t+K/2*t.^2);

    R=R0(M)+Vr(M)*t_total;
    tau=2*R/c;

    phi_r=2*pi*(fc*(t-tau)+K/2*(t-tau).^2);

    x1(m,:)=x1(m,:)+0.5*cos(phi_t-phi_r);
end
end

Z=fft2(x1);

Z=Z(:,2:ceil(Nr/2));
Z=fftshift(Z,1);
Z_abs=abs(Z);

wh=(1:ceil(Nr/2)-1)*2*pi/Nr;
wv=(-Nd/2:Nd/2-1)*2*pi/Nd;

nR=c*Fs*wh/(4*pi*K);
nV=c*wv/(4*pi*fc*Tc);

figure;
surf(nR,nV,Z_abs);

xlabel('距离');
ylabel('速度');
zlabel('幅值');

for j=1:M
[~,index]=max(Z_abs(:));
[k,l]=ind2sub(size(Z_abs),index);

wh_1=wh(l);
wv_1=wv(k);

R=c*Fs*wh_1/(4*pi*K);
v=c*wv_1/(4*pi*fc*Tc);
Z_abs(k-2:k+2,l-2:l+2)=0;

disp(R);
disp(v);
end