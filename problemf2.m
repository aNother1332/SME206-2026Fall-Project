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

signal=signal.';
x=signal(upedge(1000):downedge(1000)-1);
y=signal(downedge(1000):upedge(1001)-1);
x=x-mean(x);
y=y-mean(y);

Nrx=length(x);
Nry=length(y);

X=fft(x);
X=abs(X(2:floor(Nrx/2)+1));
fx=(1:floor(Nrx/2))*Fs/Nrx;

Y=fft(y);
Y=abs(Y(2:floor(Nry/2)+1));
fy=(1:floor(Nry/2))*Fs/Nry;

subplot(2,1,1)
stem(fx,X);
xlabel('频率');
ylabel('幅值');


subplot(2,1,2)
stem(fy,Y);
xlabel('频率');
ylabel('幅值');
   


