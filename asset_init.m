%Initialization and precomputation of assets

%Noise
N0 = sqrt(2 * Eb / Tb)/(10^(SNR/10));

%Construct Fourier matrices
if enableCoding == 0
    fourierMatrix = dftmtx(kN+1);
    invFourierMatrix = conj(fourierMatrix);
    fourierMatrixDataUW = dftmtx(kN + kUW + 1);
end

if enableCoding == 1
    fourierMatrix = dftmtx(kN+1);
    invFourierMatrix = conj(fourierMatrix);
    fourierMatrixDataUW = dftmtx(length(randomIntegers)*2+2*UWLength + 1);
end
%Initialize GMSK demodulator
gmskDemodulator = comm.GMSKDemodulator(BitOutput=true, ...
    InitialPhaseOffset=0, ...
    PulseLength = 1, ...
    SamplesPerSymbol = ovrsmp, ...
    BandwidthTimeProduct = bandwidthTime, ...
    TracebackDepth = 1);

%Autocorrelation matrix of time-averaged rss
rss = zeros(corrIndex);
for i = 1:corrIndex    
        rss((i:end),i) = avgAutocorrVec(1:(end-i+1));
        rss(i, (i+1:end)) = flip(avgAutocorrVec(i+1:end));
end

%Fourier transform of received data to construct diagonal Rss
%Rss = fourierMatrixDataUW*rss*fourierMatrixDataUW';
Rss = ifft(fft(rss));
RssVec = ones(1, size(Rss, 1));
for iterRss = 1: size(Rss, 1)
    RssVec(iterRss) = Rss(iterRss, iterRss);
end
Rss = diag(RssVec);

%Calculate theoretical BER
ebnoLin = (10.^(SNRValues/10));
theoBERGMSK = 0.5 * erfc(sqrt(0.68 * ebnoLin));
%theoBERGMSK = 0.5 * exp(-0.68 * ebnoLin);
a = 1;