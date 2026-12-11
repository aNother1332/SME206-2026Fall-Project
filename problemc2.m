c=3e8;
fc=2.253e9;
B=178e6;
Tc=1/65;
Fs=50e3; 

Nd=128;
K=B/Tc;
Nr=floor(Fs*Tc);
x4=zeros(1,Nr*Nd);

R0=50;
Vr=3;

for i=1:1:128
t=(1:Nr)/Fs;
t_total=Tc*(i-1)+t;

phi_t=2*pi*(fc*t+K/2*t.^2);

R=R0+Vr*t_total;
tau=2*R/c;

phi_r=2*pi*(fc*(t-tau)+K/2*(t-tau).^2);

x4(Nr*(i-1)+1:Nr*(i))=0.5*cos(phi_t-phi_r);
end

v=zeros(1,127);
R=zeros(1,127);
nv=1:127;

for i=1:1:127
    x=x4(Nr*(i-1)+1:Nr*(i));
    y=x4(Nr*(i)+1:Nr*(i+1));

    X=fft(x);
    X=X(2:ceil(Nr/2));
    Y=fft(y);
    Y=Y(2:ceil(Nr/2));
    X_abs=abs(X);
    Y_abs=abs(Y);

    f=(1:ceil(Nr/2)-1)*Fs/Nr;

    [~,indexX]=max(X_abs);
    [~,indexY]=max(Y_abs);

    X_angle=angle(X(indexX));
    Y_angle=angle(Y(indexY));
    delta=Y_angle-X_angle;
    if delta>pi
        delta=delta-2*pi;
    elseif delta<-pi
        delta=delta+2*pi;
    end
    v(i)=c*delta/(4*pi*fc*Tc);

    fm=abs(f(indexX));
    R(i)=c*fm/(2*K);

end

figure;
stem(nv,v);
xlabel('第i个相邻的采样周期');
ylabel('速度');

figure;
stem(nv,R);
xlabel('第i个相邻的采样周期');
ylabel('距离');

v_avg=mean(v);
disp(v_avg);

R_avg=mean(R);
disp(R_avg);