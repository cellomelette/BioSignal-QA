function statistics=detect_beats
folder=fileparts(mfilename('fullpath'));
ids={'ECGwithNoise'};
statistics=cell(1,5);
values=readmatrix(fullfile(folder,'data','ECGwithNoise.txt'));
raw=values(:,2); rate=256; offset=values(1,1);
raw=double(raw(:)); assert(isreal(raw)&&all(isfinite(raw)),'ECG必须为有限实数');
time=offset+(0:numel(raw)-1)'/rate;
u=2*rate*tan(pi*35/rate); v=2*rate*tan(pi*85/rate);
[order,~]=buttord(u,v,0.8,40,'s');
cutoff=u/(10^0.08-1)^(1/(2*order));
[z,p,k]=butter(order,cutoff,'s'); [z,p,k]=bilinear(z,p,k,rate);
ecg=filtfilt(real(zp2sos(z,p,k)),1,raw);
[num,den]=iirnotch(100/rate,4/rate); ecg=filtfilt(num,den,ecg);
index=locateR(ecg,rate); interval=diff(index)/rate;
statistics(1,:)={ids{1},numel(index),mean(interval),std(interval),60/mean(interval)};
figure;
subplot(1,2,1); plot(time,ecg); hold on;
plot(time(index),ecg(index),'o');
xlim([15 15+5*median(interval)]);
title(['记录 ' ids{1}]); xlabel('t/s'); ylabel('ECG/mV');
subplot(1,2,2); plot(time(index(2:end)),interval);
title('相邻R峰间期'); xlabel('t/s'); ylabel('RR/s');
disp(cell2table(statistics,'VariableNames',{'Signal','Beats','AverageRR','StdRR','HeartRate'}));
end

function r=locateR(x,Fs)
x=x(:); N=numel(x); clean=detrend(x);
wp=tan(pi*[5 15]/Fs);
[n,~]=buttord([5 15]/(Fs/2),[2 25]/(Fs/2),1,32);
B=diff(wp); q=(10^0.1-1)^(-1/(2*n));
Wn=2/pi*atan(sort(-[-q q]*B/2+sqrt(q^2*B^2/4+prod(wp))));
[z,p,k]=butter(n,Wn,'bandpass'); sos=real(zp2sos(z,p,k));
bp=filtfilt(sos,1,clean); der=[0;diff(bp)]*Fs; sq=abs(der).^2;
w=max(3,round(.04*Fs)); env=filter(ones(w,1)/w,1,sq); delay=floor((w-1)/2);
env=[env(delay+1:end);zeros(delay,1)]; env=env/max(max(env),eps);
assert(isreal(env)&&all(isfinite(env)),'检测包络必须为有限实数');
[pk,loc]=findpeaks(env,'MinPeakDistance',round(.20*Fs)); threshold=zeros(N,1); accepted=[];
init=pk(loc<=2*Fs); if isempty(init), init=pk; end
assert(~isempty(init),'信号中没有包络峰'); sp=prctile(init,95); np=prctile(init,30); last=1;
for j=1:numel(loc)
    th=np+.25*(sp-np); threshold(last:loc(j))=th; last=loc(j)+1;
    if pk(j)>=th&&(isempty(accepted)||loc(j)-accepted(end)>=round(.25*Fs))
        accepted(end+1,1)=loc(j); sp=.2*pk(j)+.8*sp;
    else
        np=.2*pk(j)+.8*np;
    end
end
threshold(last:end)=np+.25*(sp-np); old=accepted;
for j=2:numel(old)
    recent=diff(old(max(1,j-8):j-1)); if isempty(recent), continue; end
    if old(j)-old(j-1)>1.66*median(recent)
        q=loc>old(j-1)+round(.25*Fs)&loc<old(j)-round(.25*Fs); q=q&pk>=.5*threshold(loc);
        cand=find(q); if ~isempty(cand), [~,m]=max(pk(cand)); accepted(end+1,1)=loc(cand(m)); end
    end
end
accepted=sort(accepted);
polarity=1; if abs(prctile(clean,1))>abs(prctile(clean,99)), polarity=-1; end
r=zeros(size(accepted)); radius=round(.10*Fs);
for j=1:numel(accepted)
    ix=max(1,accepted(j)-radius):min(N,accepted(j)+radius); [~,m]=max(polarity*clean(ix)); r(j)=ix(m);
end
r=unique(r); j=2;
while j<=numel(r)
    if r(j)-r(j-1)<round(.25*Fs)
        if polarity*clean(r(j))>polarity*clean(r(j-1)), r(j-1)=[]; else, r(j)=[]; end
    else, j=j+1; end
end
r=r(r>=round(.3*Fs)+1&r<=N-round(.3*Fs));
end

