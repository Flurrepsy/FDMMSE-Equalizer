%tic

%Main simulation file
clear
close all
beep off

%Iteration and bit counter initialization
totalIterations = 0;
totalBits = 0;

bpskMod = 0; %Generate bpsk spectrum

%Loop with SNR and Monte Carlo
snrLoop = 1; %Choose to loop through SNR vector
mcLoop = 1; %Choose to loop Monte Carlo
uwLoop = 1; %Choose to loop through multiple UW lengths

%Channel options
testChannel = 1; % Set for test channel
multitapTestChannel = 1; %Set for fixed multitap channel
multitapRandChannel = 0; % Set for random multitap channel
timeVarying = 'no'; %Set time varying channel| 'yes' or 'no'
chanAWGN = 0; %Set channel to AWGN, i.e. identity matrix
delayChannel = 0; %Set delayed channel
zeroForcing = 0; %Set zf equalizer


%%
%Simulation options

%Calculate channel estimation error
chanEstErr = 0; %Set for channel matrix estimation error calculation 0 no plot, 1 magnitude, 2 phase

%Channel coding settings
enableCoding = 0; %Choose whether or not to use channel coding
codingRate = 1/2;
codeBlockSize = 1056;
codeWordLength = codeBlockSize / codingRate;
codingInfo = nrDLSCHInfo(codeBlockSize, codingRate);
codingInfo.N = codeWordLength;
codingInfo.K = codeBlockSize;
%Calculate AWGN and unequalized BER
BERAWGN = 0;
uneqBER = 0;

%Choose to plot with 1, not to plot with anythng else
plotSpectra = 0;
plotRec = 0;
plotRecPhase = 0;
plotNoisySpectra = 0;
lineWidth = 2;
if snrLoop == 1
    BERPlot = 1; %Olny if snr is looped will the ber be plotted
else
    BERPlot = 0;
end
BERPlot = 1;
%Include exact channel in BER
exactChan = 1;

parameter_init;

%Siirrä uw tänne
%Generate random unique word, this might be revised as there might be some
%advantages to have determined unique words. If there is advantages to be
%had with clever mapping of symbols, always take advantage of that since
%there are few free lunches in this world
for uwIter = 1:length(UWLength)
%parameter_init;
kN = fracSpace*dataLength; %Data sample length fractionally spaced
kUW = fracSpace * UWLength(uwIter); %Unique word length, fractionally spaced    

uniqueWord = transpose(randi([0, alphabetSize-1], UWLength(uwIter), 1)); 
sumUW = sum(uniqueWord)/UWLength(uwIter);

%Maybe something better to ensure equal amounts of 0 and 1 in UW

oddCounter = 0;

while sumUW ~= 0.5       
        uniqueWord = transpose(randi([0, alphabetSize-1], UWLength(uwIter), 1)); 
        sumUW = sum(uniqueWord)/UWLength(uwIter);
        oddCounter = oddCounter + 1;
        if oddCounter == 100
            disp('Kato pöljä tuo uw:n pituus')
        end
end

binUW = uniqueWord;

%%
%SNR loop
BERExactChan = zeros(monteCarlo, length(SNRValues));
BER = zeros(monteCarlo, length(SNRValues));
BERUnequalized = zeros(monteCarlo, length(SNRValues));
for snrIter = 1:length(SNRValues)
    tic
    for mc = 1:monteCarlo
        
        SNR = SNRValues(snrIter);    
        if snrIter == 1 && mc == 1     
            computeRss;   
            channelEstPrecomp;    
            asset_init;
        end    
        cumulativeErrorN = 0; %Initialize cumulative error counters
        cumuErrorNUneq = 0;
        cumuErrorNExactChan = 0;
        cIter = 0; %Initialize cumulative iteration counter
        while   1
            
            binary_generation;             
            %transmission;  
            Laurent;
            channel;  
            reception; 

            if BERAWGN == 1            
                BERProper(mc, snrIter) = bitErrorRateProper;
            end       
            %cumulativeErrorN
            %cumuErrorNExactChan          
            %mc
            if (cumuErrorNExactChan > errorCap && cumulativeErrorN > errorCap) == 1
                break;
            end
            if chanEstErr == 1
                break;
            end
        end

        bitErrorRate = cumulativeErrorN / (dataLength * cIter);
        
        BER(mc, snrIter) = bitErrorRate;
        if chanEstErr ~= 0
            relatChanEstError(mc, uwIter, snrIter) = sum(abs(diag(HEst)) ./ abs(diag(freqH))) / length(diag(HEst));
            relatChanPhaseError(mc, uwIter, snrIter) = sum(angle(diag(HEst)) ./ angle(diag(freqH))) / length(diag(HEst));
        end

        if uneqBER == 1
            bitErrorRateUnequalized = cumuErrorNUneq / (dataLength * cIter);
            
            BERUnequalized(mc, snrIter) = bitErrorRateUnequalized;
        end
        if exactChan == 1
            bitErrorRateExactChan  = cumuErrorNExactChan / (dataLength * cIter);
            
            BERExactChan(mc, snrIter) = bitErrorRateExactChan;
        end   
        totalIterations = totalIterations + cIter;
        totalBits = totalBits + cIter *  dataLength;
    end
    
    SNRTime = toc;
    totalTime = totalTime + SNRTime;
    
    
    text = ['UW loop number: ' num2str(uwIter) ' of ' num2str(length(UWLength)) '. SNR loop number ' num2str(snrIter) ' of ' num2str(length(SNRValues)) ' done in ' num2str(SNRTime) ' seconds. Bits sent: ' num2str(dataLength*cIter) ' UW length: ' num2str(UWLength(uwIter)) ' Total bits sent (not error calc) ' num2str(monteCarlo * dataLength*cIter) ' Maximum path delay: ' num2str(pathDelay*channelTaps/2) 'Tb'];
    disp(text)
end
if monteCarlo ==1
    BER = BER / monteCarlo;
else
    BER = sum(BER) / monteCarlo;
end
if exactChan == 1
    if monteCarlo ==1
      BERExactChan = BERExactChan / monteCarlo;
    else
      BERExactChan = sum(BERExactChan) / monteCarlo;
    end
     
end
if BERAWGN == 1  
    BERProper = sum(BERProper) / monteCarlo;
end
if uneqBER == 1
    BERUnequalized = sum(BERUnequalized) / monteCarlo;
end
%Plot ber curves with semilogy, option for exact channel plot
if BERPlot == 1
    figure
    
    semilogy(SNRValues, BER, 'Linewidth', lineWidth, 'marker', 'o')   

    hold on
    if exactChan == 1        
        semilogy(SNRValues, BERExactChan, 'Linewidth', lineWidth, 'marker', 'o')
    end
    if BERAWGN == 1
        semilogy(SNRValues, BERProper, 'Linewidth', lineWidth)
    end
    if uneqBER == 1
        semilogy(SNRValues, BERUnequalized, 'Linewidth', lineWidth, 'marker', 'o')        
    end    
    semilogy(SNRValues, theoBER(SNRValues(2):SNRValues(end)+1), 'Linewidth', lineWidth, 'marker', 'o') 
    %semilogy(SNRValues, theoBERGMSK(1:length(SNRValues)), 'Linewidth', lineWidth, 'marker', 'o') 
    if zeroForcing == 0
        legend('BER', 'BER Exact Channel', 'Unequalized BER', 'BER Antipodal Theoretical', 'Interpreter', 'latex')
    else
         legend('ZF BER', 'ZF BER Exact Channel', 'BER Antipodal Theoretical', 'Interpreter', 'latex')
    end
    ylim([10e-7, 1])
    xlim([0,max(SNRValues)+1])
    xlabel('$\frac{E_b}{N_0}$ dB', 'Interpreter', 'latex')
    ylabel('BER', 'Interpreter', 'latex')
    grid on
    title(' TS Length: ', num2str(UWLength(uwIter)) , 'Interpreter', 'latex')
end
end
%figure
if chanEstErr == 1
   % figure
    for k = 1:length(UWLength)
        uwLegend{k} = ['TS Length : ' num2str(UWLength(k))];
    end
    relatChanEstError = sum(relatChanEstError) / mc;
    for k = 1:length(UWLength)
        for i = 1:length(SNRValues)
            relatErrVec(i) = relatChanEstError(:,k,i);
        end
        plot(SNRValues, relatErrVec, 'Linewidth', lineWidth, 'marker', 'o')
        hold on

    end
    legend(uwLegend)
    xlim([0,max(SNRValues)])
    xlabel('$\frac{E_b}{N_0}$ dB', 'Interpreter', 'latex')
    ylabel('Relative Channel Estimation Error', 'Interpreter', 'latex')    
    grid on
end


    if chanEstErr == 1
        figure
        for k = 1:length(UWLength)
            uwLegend2{k} = ['TS Length : ' num2str(UWLength(k))];
        end
        relatChanPhaseError = sum(relatChanPhaseError) / mc;
        for k = 1:length(UWLength)
            for i = 1:length(SNRValues)
                relatErrVecPhase(i) = relatChanPhaseError(:,k,i);
            end
            plot(SNRValues, relatErrVecPhase, 'Linewidth', lineWidth, 'marker', 'o')
            hold on
                    %plot(SNRValues, relatErrVecPhase, 'Linewidth', lineWidth, 'marker', 'o')
        hold on
    end

        legend(uwLegend2)
        xlim([0,max(SNRValues)])
        xlabel('$\frac{E_b}{N_0}$ dB', 'Interpreter', 'latex')
        ylabel('Relative Channel Phase Estimation Error', 'Interpreter', 'latex')    
        grid on
    end
    
%plot(diag(abs(HEst)/abs(freqH)))
text = ['Total elapsed time: ' num2str(totalTime) ' Total iteration count: ' num2str(totalIterations) ' Total bits sent: ' num2str(totalBits)];
disp(text)
a = 1;
%toc