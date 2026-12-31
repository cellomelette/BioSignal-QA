function design_lowpass
sampleRate=1; passEdge=0.2; stopEdge=0.3;
[n,~]=cheb2ord(2*passEdge/sampleRate,2*stopEdge/sampleRate,0.9,28);
[z,p,g]=cheby2(n,28,2*stopEdge/sampleRate);
[b,a]=zp2tf(z,p,g);
f=sort(unique([linspace(0,sampleRate/2,50001) passEdge stopEdge]))';
h=freqz(real(zp2sos(z,p,g)),f,sampleRate);
atten=-20*log10(max(abs(h),1e-15));
ip=f<=passEdge; is=f>=stopEdge;
assert(max(atten(ip))<=1+1e-6 && min(atten(is))>=25-1e-6,'滤波指标未满足要求');
disp('分子系数：'); disp(b);
disp('分母系数：'); disp(a);
disp('H(z)=sum(b(k+1)*z^(-k))/sum(a(k+1)*z^(-k))');
fprintf('数字阶数=%d，通带衰减=%.5f dB，阻带衰减=%.5f dB\n',...
    numel(p),max(atten(ip)),min(atten(is)));
figure;
subplot(1,2,1); plot(f,abs(h));
xlabel('频率/Hz'); ylabel('幅值'); title('切比雪夫II型低通');
subplot(1,2,2); plot(f,-atten); ylim([-100 2]);
xlabel('频率/Hz'); ylabel('增益/dB'); title('幅频特性');
end
