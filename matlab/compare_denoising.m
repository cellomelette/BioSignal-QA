function compare_denoising
folder=fileparts(mfilename('fullpath'));
source={'PPGwithNoise.txt','ECGwithNoise.txt'};
rate=[200 256]; pass=[12 35]; stop=[35 85];
for m=1:2
    signal=readmatrix(fullfile(folder,'data',source{m}));
    raw=signal(:,2); F=rate(m); time=signal(1,1)+(0:numel(raw)-1)'/F;
    [order,~]=buttord(2*pi*pass(m),2*pi*stop(m),0.8,40,'s');
    cutoff=2*pi*pass(m)/(10^0.08-1)^(1/(2*order));
    [num,den]=butter(order,cutoff,'s');
    [num1,den1]=impinvar(num,den,F); num1=num1*sum(den1)/sum(num1);
    impulse=filter(num1,den1,raw);
    a=2*F*tan(pi*pass(m)/F); b=2*F*tan(pi*stop(m)/F);
    [order,~]=buttord(a,b,0.8,40,'s');
    cutoff=a/(10^0.08-1)^(1/(2*order));
    [zero,pole,gain]=butter(order,cutoff,'s');
    [zero,pole,gain]=bilinear(zero,pole,gain,F);
    sections=real(zp2sos(zero,pole,gain)); linear=sosfilt(sections,raw);
    bn=1; an=1;
    if m==2
        [bn,an]=iirnotch(100/F,4/F);
        impulse=filter(bn,an,impulse); linear=filter(bn,an,linear);
    end
    waves={raw,impulse,linear}; names={'输入信号','冲激响应不变法','双线性法'};
    figure;
    for j=1:3
        subplot(3,1,j); plot(time,waves{j}); xlim([0 5]);
        title(names{j}); xlabel('t/s'); ylabel('幅值');
    end
    figure;
    for j=1:3
        [frequency,magnitude]=fftAmplitude(waves{j},F);
        subplot(3,1,j); plot(frequency,magnitude);
        title(names{j}); xlabel('f/Hz'); ylabel('幅度');
    end
    frequency=linspace(0,F/2,10001)';
    notch=freqz(bn,an,frequency,F);
    hi=freqz(num1,den1,frequency,F).*notch;
    hb=freqz(sections,frequency,F).*notch;
    figure; plot(frequency,20*log10(max(abs(hi),1e-12))); hold on;
    plot(frequency,20*log10(max(abs(hb),1e-12)));
    ylim([-100 2]); legend('冲激响应不变法','双线性法');
    xlabel('f/Hz'); ylabel('增益/dB');
end
end

function [f,A]=fftAmplitude(signal,rate)
count=numel(signal); A=abs(fft(signal-mean(signal)))/count;
A=A(1:floor(count/2)+1);
if rem(count,2)==0, A(2:end-1)=2*A(2:end-1); else, A(2:end)=2*A(2:end); end
f=(0:floor(count/2))'*rate/count;
end
