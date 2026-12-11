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

disp(length(upedge));
disp(length(downedge));

R=zeros(1,length(upedge)-1);
v=zeros(1,length(upedge)-1);

signal=signal.';

Nfft=2048;
Zx=zeros(M,Nfft/2);
Zy=zeros(M,Nfft/2);

f=(1:Nfft/2)*Fs/Nfft;

for j=1:length(upedge)-1
    x=signal(upedge(j):downedge(j)-1);
    y=signal(downedge(j):upedge(j+1)-1);

    x=x-mean(x);
    y=y-mean(y);

    X=fft(x,Nfft);
    X=abs(X(2:Nfft/2+1));

    Y=fft(y,Nfft);
    Y=abs(Y(2:Nfft/2+1));

    Zx(j,:)=X;
    Zy(j,:)=Y;
    
end

Zx_mean=mean(Zx,1);
Zy_mean=mean(Zy,1);

Zx=Zx-Zx_mean;
Zy=Zy-Zy_mean;

Zx(Zx<0)=0;
Zy(Zy<0)=0;


for j=1:length(upedge)-1
    X=Zx(j,:);
    Y=Zy(j,:);
    if j==1
        X(f<3000|f>3500)=0;
        Y(f<3000|f>3500)=0;
    else
        X(abs(f-fup)>200)=0;
        Y(abs(f-fdown)>200)=0;
    end

    [~,indexx]=max(X);
    fup=f(indexx);

    [~,indexy]=max(Y);
    fdown=f(indexy);

    R(j)=c*(fup+fdown)/(4*K);
    v(j)=c*(fup-fdown)/(4*fc);

end

t=(upedge(1:end-1)-1)/Fs;

figure;
plot(t,R);
xlabel('时间/s');
ylabel('距离/m');
title('距离随时间的变化');

figure;
plot(t,v);
xlabel('时间/s');
ylabel('速度/(m/s)');
title('速度随时间的变化');