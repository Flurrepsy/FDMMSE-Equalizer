%Receiver
cIter = cIter + 1;
reset(gmskDemodulator);
release(gmskDemodulator);

%Sampling of received signal 
recSamples = sGMSK(3.5*ovrsmp:end); %3.5 discards first two samples as dummies, fractionally spaced
%rng(nSeed);
recSamples = awgn(recSamples, SNR); %Add same noise as modulated signal

recSamples = recSamples(1:(ovrsmp/fracSpace):end);
recSamples = recSamples(1:end-1); %Discard dummy samples from end
%Temporary pass of samples through test channel 
%freqH = fft(ifft(timeH));
freqH = (1/size(timeH, 1)) * fourierMatrixDataUW * timeH * fourierMatrixDataUW'; 
%freqHTest = (1/size(timeH, 1)) * fourierMatrixDataUW' * timeH * fourierMatrixDataUW;
%freqH = diag(freqH) .*eye(size(freqH, 1)) ; %Discard small nondiagonal entries
if testChannel == 1
    recSamples = timeH * transpose(recSamples);
end

%Separate UW from data and construct frequency domain representations
recUWSamples = recSamples(1:(length(uniqueWord)+1)*fracSpace-1);
recDataSamples = recSamples(((length(uniqueWord)*2+1)):(end));
recSamplesFreq = fft(recSamples);
recUWSamplesFreq = fft(recUWSamples);
recDataSamplesFreq = fft(recDataSamples);


%Plot FS UW and data phase shifts
if plotRecPhase == 1
    figure
    plot(unwrap(angle(recUWSamples)), 'Linewidth', lineWidth)
    grid on
    figure
    plot(unwrap(angle(recDataSamples)), 'Linewidth', lineWidth)
    grid on
end

%Channel estimation
hTapsEst = zeros(1, size(chanLS, 1));
for hEstIter = 1:size(chanLS, 1)
    if hEstIter == 1
        hTapsEst(hEstIter) = chanLS(hEstIter, 1:length(recUWSamples))*recUWSamples(hEstIter:end);
    else
        %hTapsEst(hEstIter) = chanLS(hEstIter, ((hEstIter-1)*pathDelay+1):end) * recUWSamples(((hEstIter-1)*pathDelay+1):end); % Tämä toimii delay 2 ei 3 taps, kulma ok pitempi delay
        hTapsEst(hEstIter) = chanLS(hEstIter, 1:length(recUWSamples)) * recUWSamples;
        %hTapsEst(hEstIter) = chanLS(hEstIter, (pathDelay*(hEstIter-1)+1):end)*recUWSamples(((pathDelay)*(hEstIter-1)+1:end)); %Tämä toimii delay 2 ei 3 taps
        
        
        
    end
end
%hTapsEst = downsample(hTapsEst, pathDelay);
hEst = zeros(size(recSamples, 1), size(recSamples, 1));
if delayChannel == 0
    for i = 1:(size(recSamples, 1))
        hEst(i:(i+channelTaps-1), i) = hTapsEst;
    end
    hEst((end - channelTaps + 2):end, :) = [];
end

if delayChannel == 1
    hEst = zeros((length(uwAndData)-4)*fracSpace+1);
    hTapsEst = upsample(hTapsEst, pathDelay);
            for i = 1:size(recSamples, 1)          
            hEst(i:i+length(channelCoeffs)-1, i) = hTapsEst;           
        end     
        hEst((end-channelTaps*pathDelay+2):end, :) = []; 
end

HEst = (1/size(hEst, 1)) * fourierMatrixDataUW * hEst * fourierMatrixDataUW';

%MMSE equalizer

%invMtx = HEst * Rss * HEst' + N0 * eye(kN+1);
%for i = 1:size(invMtx, 1)
    %invMtx(i, i) = 1/ invMtx(i, i);
%end
Rss = real(Rss);
%J = Rss * HEst' /(HEst * Rss *HEst' + N0 * eye(kN + kUW +1));
%Rss = eye(size(Rss, 1));

%JTest = zeros((dataLength+UWLength(uwIter))*fracSpace+1, (dataLength+UWLength(uwIter))*fracSpace+1);

%for i = 1:size(Rss, 1)
    %JTest(i, i) = Rss(i ,i)* conj(HEst(i, i)) * (Rss(i, i) * HEst(i, i) * conj(HEst(i, i)) + N0)^-1;
%end



if zeroForcing == 0
    JTest =diag(Rss) .* conj(diag(HEst)) .* (diag(Rss) .* diag(HEst) .* conj(diag(HEst)) + N0 .* diag(eye(size(Rss, 1)))).^-1;
else
     JTest =diag(Rss) .* conj(diag(HEst)) .* (diag(Rss) .* diag(HEst) .* conj(diag(HEst))).^-1;
end

if exactChan == 1
    if zeroForcing == 0
        JExactChan =diag(Rss) .* conj(diag(freqH)) .* (diag(Rss) .* diag(freqH) .* conj(diag(freqH)) + N0 .* diag(eye(size(Rss, 1)))).^-1;
    else
        JExactChan =diag(Rss) .* conj(diag(freqH)) .* (diag(Rss) .* diag(freqH) .* conj(diag(freqH))).^-1;
    end
end

SEqual = JTest .* recSamplesFreq; 

if exactChan == 1
    SEqualExactChan = JExactChan .* recSamplesFreq;
end
 
%Time domain equalized signal and signal poewr normalization
sEqual = ifft(SEqual);

%Remove UW
sEqual = sEqual(((length(uniqueWord)*2+1)):(end));

if exactChan == 1
    %SEqualExactChan = transpose( SEqualExactChan);
    sEqualExactChan = ifft(SEqualExactChan);
    sEqualExactChan = sEqualExactChan(((length(uniqueWord)*2+1)):(end));
    
end
%Compare noiseless signal to equalized signal

if plotRec == 1

    figure    
    plot(unwrap(angle(sEqual)), 'Linewidth', lineWidth)
    hold on
    plot(unwrap(angle(recDataSamplesNoiseless)), 'Linewidth', lineWidth)
    hold on 
    plot(unwrap(angle(recDataSamples)), 'Linewidth', lineWidth)
    hold on 
    plot(unwrap(angle(recDataSamplesNoiselessNochan)), 'Linewidth', lineWidth)
    hold on    
    plot(unwrap(angle(sEqualExactChan)), 'Linewidth', lineWidth)        
    legend('Equalized', 'Noiseless With Channel', 'Unequalized', 'Noiseless No Channel', 'Exact Channel')
    

    title('Time domain equalized and noiseless phase shifts')
    grid on

end

%After equalization, filter signal and demodulate, also remove fractional
%spacing
sEqual = vertcat([1], sEqual(1:2:end), [1; 1]);
sEqFilt0 = filter(C0, 1, upsample(sEqual, ovrsmp));
sEqFilt1 = filter(C1, 1, upsample(sEqual, ovrsmp));
sEqFilt = sEqFilt0 + sEqFilt1;
sEqFilt = sEqFilt(3.5*ovrsmp:(end-ovrsmp/2-1));

if exactChan == 1    
    sEqualExactChan = vertcat([1], sEqualExactChan(1:2:end), [1; 1]);
    sEqualExactChanFilt0 = filter(C0, 1, upsample(sEqualExactChan, ovrsmp));
    sEqualExactChanFilt1 = filter(C1, 1, upsample(sEqualExactChan, ovrsmp));
    sEqualExactChanFilt = sEqualExactChanFilt0 + sEqualExactChanFilt1;
    sEqualExactChanFilt = sEqualExactChanFilt(3.5*ovrsmp:(end-ovrsmp/2-1));
end

%recSamples = noisySignal(3.5*ovrsmp:(ovrsmp/fracSpace):end);
reset(gmskDemodulator);
receivedDataEq = gmskDemodulator(sEqFilt(1:(end)));

if exactChan == 1
    release(gmskDemodulator);
    reset(gmskDemodulator);
    receivedDataEqExactChan = gmskDemodulator(sEqualExactChanFilt(1:(end)));
    receivedDataEqExactChan = receivedDataEqExactChan(1:end);
end

%Demodulate GMSK modulated AWGN signal
if BERAWGN == 1
    release(gmskDemodulator);
    reset(gmskDemodulator);
    properRecData = gmskDemodulator(transpose(noisyModulatedSignal));
    properRecData = properRecData((UWLength+1):end);
end
%Demodulate unequalized GMSK signal
if uneqBER == 1
    noisyDataSignal = noisySignal(3.5*ovrsmp:(ovrsmp/fracSpace):end); %3.5 discards first two samples as dummies
    noisyDataSignal = noisyDataSignal(1:end-1);        
    noisyDataSamplesChan = timeH * transpose(noisyDataSignal);
    noisyDataSamplesChan = noisyDataSamplesChan(((length(uniqueWord)*2+1)):(end));
    %Filter signal
    sNoEqual = vertcat([1], noisyDataSamplesChan(1:2:end), [1; 1]);
    sNoEqFilt0 = filter(C0, 1, upsample(sNoEqual, ovrsmp));
    sNoEqFilt1 = filter(C1, 1, upsample(sNoEqual, ovrsmp));
    sNoEqFilt = sNoEqFilt0 + sNoEqFilt1;    
    sNoEqFilt = sNoEqFilt(3.5*ovrsmp:(end-ovrsmp/2-1));
    release(gmskDemodulator);
    reset(gmskDemodulator);
    unequalizedData = gmskDemodulator(sNoEqFilt);
end

%%Demapping of pseudosymbols
%Insert received pseudosymbols here once the system is finished, for now
%use pseudosymbols determined in Laurent.m as test symbols, also the
%received data will not have the UW present

for i = 1:nOfBlocks
    for k = 1:length(aTil0Rec)
        if  k<=1
            demapSymbols1(k) = aTil0Rec(k) / (1j * referenceSymbols(k));
            demapSymbols2(k) =  aTil1Rec(k) / (1j * referenceSymbols(k));
        elseif k<=2
            demapSymbols1(k) = aTil0Rec(k) / (1j * aTil0Rec(k-1));
            demapSymbols2(k) =  aTil1Rec(k) / (1j * referenceSymbols(k));
        else
             demapSymbols1(k) = aTil0Rec(k) / (1j * aTil0Rec(k-1));
             demapSymbols2(k) = aTil0Rec(k) / (1j * aTil0Rec(k-2));
        end
    end
end
%}
%Decoding of LDPC
if enableCoding == 1
    receivedDataEq = nrLDPCDecode(receivedDataEq, 1, 10);
    if uneqBER == 1
        unequalizedData = ldpcDecode(unequalizedData, decoderCfg, decodeIter, DecisionType='soft');
    end

    if exactChan == 1
        receivedDataEqExactChan = ldpcDecode(receivedDataEqExactChan, decoderCfg, decodeIter, DecisionType='soft');
    end

end
%Error rate calculation, replace uwAndData with received data from
%demapping

if BERAWGN == 1
    nOfErrorsProper = sum(abs(properRecData(3:end) - binaryData(2:(end-1))));
    bitErrorRateProper = nOfErrorsProper / dataLength;
end
if uneqBER == 1
    nOfErrorsUnequalized = sum(abs(unequalizedData(2:end) - binaryData(1:end-1)));
    cumuErrorNUneq = cumuErrorNUneq + nOfErrorsUnequalized;
end
if exactChan == 1
    nOfErrorsExactChan = sum(abs(receivedDataEqExactChan(2:end) - binaryData(1:end-1)));
    cumuErrorNExactChan =  cumuErrorNExactChan + nOfErrorsExactChan;    

end
nOfErrors = sum(abs(receivedDataEq(2:end) - binaryData(1:end-1)));
cumulativeErrorN = cumulativeErrorN + nOfErrors;

%Make BPSK spectrum raised cosine
if bpskMod == 1 && snrIter == 1 && mc == 1 
    bpskModData =  pskmod(binaryData, 2,   'InputType' , 'bit' );
    txFilter = comm.RaisedCosineTransmitFilter("FilterSpanInSymbols",4,"OutputSamplesPerSymbol",16);
    txfilterOut = txFilter(bpskModData);
    figure
    meanfreq(txfilterOut);
    figure
    powerbw(txfilterOut);
end
if plotNoisySpectra == 1
    figure
    spectrumGMSK = 10*log10(abs(fftshift(fft(noisySignal(4*ovrsmp:end))))/length(noisySignal(4*ovrsmp:end)));
    hold on
    grid on
    figure
    meanfreq(noisySignal);
    figure
    meanfreq(sGMSK);
    figure
    powerbw(sGMSK);
end

