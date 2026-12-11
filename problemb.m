load('fmcw_basic_b.mat');

c=3e8;
B=150e6;
fc=77e9;
Tc=8e-6;
Nr=1024;
Nd=128;

K=B/Tc;
Fs=Nr/Tc;
v=zeros(1,127);
R=zeros(1,127);
nv=1:127;

for i=1:1:127
x=x2(Nr*(i-1)+1:Nr*(i));
y=x2(Nr*(i)+1:Nr*(i+1));

X=fft(x);
X=X(2:512);
Y=fft(y);
Y=Y(2:512);
X_abs=abs(X);
Y_abs=abs(Y);

f=(1:511)*Fs/Nr;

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
