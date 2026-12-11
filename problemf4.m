data=readmatrix("fmcw_bonus_f.csv");
signal=data(:,1);
sync=data(:,2);

Fs=50e3;
fc=2.253e9;
B=178e6;
Tt=1/65;
K=2*B/Tt;
c=3e8;

for i=1:length(sync)
    if(sync(i)>1)
        sync(i)=1;
    else
        sync(i)=0;
    end
end

change=diff(sync);
upedge=find(change==1)+1;
downedge=find(change==-1)+1;

M=length(upedge)-1;

R=zeros(1,M);
v=zeros(1,M);

signal=signal.';

Nfft=2048;
f=(1:Nfft/2)*Fs/Nfft;

for j=1:M

    x=signal(upedge(j):downedge(j)-1);
    y=signal(downedge(j):upedge(j+1)-1);

    x=x-mean(x);
    y=y-mean(y);

    X=fft(x,Nfft);
    X=abs(X(2:Nfft/2+1))/length(x);

    Y=fft(y,Nfft);
    Y=abs(Y(2:Nfft/2+1))/length(y);

    X(f<2500)=0;
    Y(f<2500)=0;

    if j==1
        X(f<3000|f>3500)=0;
        Y(f<3000|f>3500)=0;
    else
        X(abs(f-f_previous)>75)=0;
        Y(abs(f-f_previous)>75)=0;
    end

    Z=X+Y;
    [~,index]=max(Z);
    f_peak=f(index);

    X(abs(f-f_peak)>75)=0;
    Y(abs(f-f_peak)>75)=0;

    [~,indexx]=max(X);
    fup=f(indexx);

    [~,indexy]=max(Y);
    fdown=f(indexy);

    f_previous=f_peak;

    R(j)=c*(fup+fdown)/(4*K);
  
end

R_smooth=movmean(R,65);
t=(upedge(1:end-1)-1)/Fs;
v=gradient(R_smooth,t);
v_smooth=movmean(v,65);

figure;
plot(t,R);
xlabel('时间');
ylabel('距离');

figure;
plot(t,R_smooth);
xlabel('时间');
ylabel('平滑处理后的距离');

figure;
plot(t,v);
xlabel('时间');
ylabel('速度');

figure;
plot(t,v_smooth);
xlabel('时间');
ylabel('平滑处理后的速度');

