function run_pipeline
% Synthetic inputs only. No recordings or network access.
base=fileparts(mfilename('fullpath'));
folder=fullfile(base,'data');
if ~exist(folder,'dir'), mkdir(folder); end
t=(0:1/256:32-1/256)';
phase=mod(t,1)-0.5;
ecg=exp(-0.5*(phase/0.018).^2) + 0.08*sin(2*pi*50*t) + 0.1*sin(pi*t);
writematrix([t ecg],fullfile(folder,'ECGwithNoise.txt'),'Delimiter','tab');
t=(0:1/200:32-1/200)';
ppg=sin(2*pi*t)+0.2*sin(4*pi*t)+0.2*sin(2*pi*45*t);
writematrix([t ppg],fullfile(folder,'PPGwithNoise.txt'),'Delimiter','tab');
design_highpass;
design_lowpass;
design_bandpass;
compare_denoising;
stats=detect_beats;
assert(stats{1,2}==32 && abs(stats{1,3}-1)<0.01,'Beat regression failed');
end
