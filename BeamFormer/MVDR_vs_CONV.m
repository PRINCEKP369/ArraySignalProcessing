clc;
clear;
close all;

Fs = 12800;
F = 2700;
snrdB = [10,15,10];
snr_lin = 10.^(snrdB/10);

SigBin = sqrt(snr_lin);

Snap = 1000;
Kn = (1/sqrt(2))*(randn(Snap,length(snr_lin)) + 1j*(rand(Snap,length(snr_lin))));

SigBinSnap = diag(SigBin) * Kn.';


m = 32;
d = 0.245;
c = 1500;
theta = [60,90,120];
del = (0:m-1)'*d*cosd(theta)/c;
A = exp(-1j*2*pi*F*del);

SensSig = A*SigBinSnap;

R = (1/Snap) .* (SensSig*SensSig');

R = (R+eye(m)*0.001);



Noise = randn(m,Snap) + 1j*randn(m,Snap);

SensSig = SensSig + Noise;

del1 = (0:m-1)'*d*cosd(1:180)/c;
StVec = exp(-1j*2*pi*F*del1);

Num = R\StVec;
Den = sum(conj(StVec).*Num,1);
W = Num./Den;

Beam = StVec'*SensSig;
pow = mean(abs(Beam).^2,2);
pow1 = 10*log10(pow/max(pow));

Beam = W'*SensSig;
pow = mean(abs(Beam).^2,2);
pow2 = 10*log10(pow/max(pow));


figure(1)
plot(pow1)
hold on;
plot(pow2)
grid on;


