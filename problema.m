load('fmcw_basic_a.mat');

c=3e8;
B=150e6;
Tc=8e-6;
Nr=1024;
Nd=128;

K=B/Tc;
Fs=Nr/Tc;

x=x1(1:Nr);

X=fft(x);
X=fftshift(X);
X=abs(X);

f=(-Nr/2:Nr/2-1)*Fs/Nr;
[~,index]=max(X);

fm=abs(f(index));

R=c*fm/(2*K);
disp(R);

figure;
plot(f, X);
xlabel('频率');
ylabel('幅值');
