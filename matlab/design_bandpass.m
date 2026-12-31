function design_bandpass
sampleRate=1e5; passEdge=[2e4 3e4]; stopEdge=[1.5e4 3.5e4];
[n,~]=buttord(2*passEdge/sampleRate,2*stopEdge/sampleRate,1,44);
u=tan(pi*passEdge/sampleRate); d=u(2)-u(1);
c=(10^0.1-1)^(-1/(2*n));
w=2/pi*atan(sort(-[-c c]*d/2+sqrt(c^2*d^2/4+prod(u))));
[z,p,g]=butter(n,w,'bandpass');
[b,a]=zp2tf(z,p,g);
f=sort(unique([linspace(0,sampleRate/2,50001) passEdge stopEdge]))';
h=freqz(real(zp2sos(z,p,g)),f,sampleRate);
atten=-20*log10(max(abs(h),1e-15));
ip=f>=passEdge(1)&f<=passEdge(2); is=f<=stopEdge(1)|f>=stopEdge(2);
assert(max(atten(ip))<=1+1e-6 && min(atten(is))>=44-1e-6,'滤波指标未满足要求');
disp('分子系数：'); disp(b);
disp('分母系数：'); disp(a);
disp('H(z)=sum(b(k+1)*z^(-k))/sum(a(k+1)*z^(-k))');
fprintf('数字阶数=%d，通带衰减=%.5f dB，阻带衰减=%.5f dB\n',...
    numel(p),max(atten(ip)),min(atten(is)));
figure;
subplot(1,2,1); plot(f/1000,abs(h));
xlabel('频率/kHz'); ylabel('幅值'); title('巴特沃斯带通');
subplot(1,2,2); plot(f/1000,-atten); ylim([-100 2]);
xlabel('频率/kHz'); ylabel('增益/dB'); title('幅频特性');
end
