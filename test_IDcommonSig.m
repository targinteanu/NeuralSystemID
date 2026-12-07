load('/Users/torenarginteanu/Desktop/Data_PD/PD26N007/SavedTable1375HzLT.mat')
Tbl = Tbl(Tbl.Time>=seconds(9160) & Tbl.Time<=seconds(9280), :);
x = Tbl.CLFP_AP_T___Central;
t = Tbl.Time;
Fs = 1/median(seconds(diff(Tbl.Time)));
F50 = fir1(1023,[45,55]/(Fs/2));
Fl = fir1(2047,[1,24]/(Fs/2));
a = filtfilt(Fl,1,x);
b = filtfilt(F50,1,x); b = envelope(b); b = filtfilt(Fl,1,b);
a = a/std(a); b = b/std(b);
A = hilbert(a); B = hilbert(b);
A = [real(A), imag(A)]; B = [real(B), imag(B)];
[C,S,L] = pca([A, B]);
figure; plot(t, A); hold on; grid on; plot(t, B);
plot(t, S(:,1:2), '--');
legend('Ar','Ai','Br','Bi','PC1','PC2')