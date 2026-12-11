data=readmatrix("fmcw_bonus_f.csv");
signal=data(:,1);
sync=data(:,2);

Fs=50e3;
fc=2.253e9;
B=178e6;
Tt=1/65;
K=2*B/Tt;
c=3e8;

for i=1:1500000 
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
for j=1:length(upedge)-1
    x=signal(upedge(j):downedge(j)-1);
    y=signal(downedge(j):upedge(j+1)-1);
    x=x-mean(x);
    y=y-mean(y);
    
    Nrx=length(x);
    Nry=length(y);
    
    X=fft(x);
    X=abs(X);
    fx=(2:floor(Nrx/2)+1)*Fs/Nrx;
    [~,indexx]=max(X);
    fup=abs(fx(indexx));

    Y=fft(y);
    Y=abs(Y);
    fy=(2:floor(Nry/2)+1)*Fs/Nry;
    [~,indexy]=max(Y);
    fdown=abs(fy(indexy));

    R(j)=c*(fup+fdown)/(4*K);
    v(j)=c*(fup-fdown)/(4*fc);
end 

t=(upedge(1:end-1)-1)/Fs;

figure;
plot(t,R);
xlabel('时间');
ylabel('距离');

figure;
plot(t,v);
xlabel('时间');
ylabel('速度');


   
    