%Channel

%Pass signal through channel

%Add noise
SNR = convertSNR(SNR, 'ebno', BitsPerSymbol=1);
%rng(nSeed);
noisySignal = awgn(sGMSK, SNR);

%%
% Channel 

%Test channel with multitap or single tap channel
if testChannel == 1    
    if multitapRandChannel == 1
        channelCoeffs = (1/sqrt(2)) * randn(channelTaps, 1) + 1j * randn(channelTaps, 1);        
        timeH = zeros((kN+ kUW +2), (kN+ kUW +2));
        for i = 1:(fracSpace*kN+2);
            if i < channelTaps
            end
            timeH(i:(i+channelTaps-1), i) = channelCoeffs;
        end        
    end
    
    if multitapTestChannel == 1
       if delayChannel == 1
           channelCoeffs = 0;
       % for tapsIter = 1:channelTaps
            
             for tapsIter = 1:channelTaps
                channelCoeffs(tapsIter) = 1/tapsIter * exp(1j*2*pi*rand);
                %channelCoeffs(tapsIter) = 1/tapsIter * exp(1j*2*pi*rand); % Use for worse channel  
             end    
            channelCoeffs = upsample(channelCoeffs, pathDelay);

             %Test coefficients with two entries
        %end    
        timeH = zeros((length(uwAndData)-4)*fracSpace+1);        
        for i = 1:(length(uwAndData)-4)*fracSpace+1            
            timeH(i:i+length(channelCoeffs)-1, i) = channelCoeffs;           
        end     
        timeH((end-channelTaps*pathDelay+2):end, :) = []; 
       end
       if delayChannel == 0
             for tapsIter = 1:channelTaps
                channelCoeffs(tapsIter) = 1/(tapsIter) * exp(1j*2*pi*rand);
             end    
            % channelCoeffs = [exp(-1j*2*pi*1/3) ; 0.5*exp(1j*2*pi*1/3)];
        timeH = zeros((length(uwAndData)-4)*fracSpace+1);        
        for i = 1:(length(uwAndData)-4)*fracSpace+1            
            timeH(i:i+channelTaps-1, i) = channelCoeffs;           
        end     
       end
    end
    
    
    %Singletap channel
    if multitapTestChannel == 0
        timeH =1 * eye(kN+ kUW +2) + 20 * 1j * eye(kN+ kUW + 2); %Temporary fractionally spaced test channel
    end
end

%Channel for block continuity with different shape, since the signals are
%stored in a matrix they can be used to create correct ISI in the current
%block,
%Channel generation must take into account the channel tap amount to extend
%the new channel, Use if statement to check if block is the first one sent

%Clip off upper rows and latter columns
if multitapTestChannel == 1 && delayChannel == 0
    timeH((end-length(channelCoeffs)+2):end, :) = [];
    %
end
%timeH = transpose(timeH); %Make channel into proper orientation, lazy fix but oh well

if chanAWGN == 1
    timeH = 0;
    timeH = eye(length(recSamples));
end

%%
%Plotting
if plotSpectra == 1
    figure
    plot(unwrap(angle(noisySignal/pi)))
    set(gca, 'XTick', 0:ovrsmp:length(sGMSK))
    grid on
    
    figure
    plot(abs(noisySignal))
    set(gca, 'XTick', 0:ovrsmp:length(sGMSK))
    grid on
    
    figure
    spectrumGMSKNoise = 10*log10(abs(fftshift(fft(noisySignal)))/length(noisySignal));
    plot(spectrumGMSKNoise)
    grid on
end
