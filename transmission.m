%Transmission

%Initialize GMSK modulator
gmskModulator = comm.GMSKModulator(BitInput=1,...
    InitialPhaseOffset=0, ...
    PulseLength = 1, ...
    BandwidthTimeProduct = bandwidthTime, ...
    SamplesPerSymbol = ovrsmp);

for i = 1:length(uwAndData)
    if uwAndData(i) == -1
        testSymbols(i) = 0;
    else
        testSymbols(i) = 1;
    end
end
%Modulate all blocks
binaryData = vertcat(transpose(binUW), binaryData);
for i = 1:nOfBlocks
    %reset(gmskModulator);
   modulatedSignal(i, :) = gmskModulator(binaryData);
end

%Noise and channel, defined by initialized parameters

%Noise
%Add noise to each block
for i = 1:nOfBlocks
    %rng(nSeed);
    noisyModulatedSignal(i, :) = awgn(modulatedSignal(i, :), SNR);
end
%Channel
switch timeVarying
    case 'no'
    
    case 'yes'

end
