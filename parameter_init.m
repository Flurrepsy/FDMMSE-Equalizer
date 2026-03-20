%Parameter initialization

%Noise parameters
sigSquared = 0.1; %Noise variance
nSeed = 1337; %Set noise seed to have similar noise in comparisons
totalTime = 0;

%Load theoretical BPSK BER
load('BERBPSK.mat');
theoBER = BERBPSK.data{1, 2};
if snrLoop == 1
    SNRValues = [0:1:8];
else
    SNRValues = [8];
end

%Simulation parameters
if mcLoop == 1
    monteCarlo = 50; %Number of Monte Carlo iterations
else
    monteCarlo = 1; %If not looping, set value to 1
end

iterCap = 100; %Maximum number of iterations
errorCap = 50; %Required number of errors

%Channel parameters
if chanAWGN == 1
    channelTaps = 1; %Set channel taps to 1 for AWGN
else
    channelTaps = 20; %Channel tap number, preferably less than UW length
end
pathDelay = 1;

%Modulation parameters
alphabetSize = 2; %Set the modulation order M, minimum 2 for binary
h = 0.5; %Modulation index, 0.5 for GMSK
Eb = 1; %Energy per bit
fc = 1; %Carrier frequency
Tb = 1/6;%1/fc; %Bit time
BT = 2;
L = 4; %Phase pulse duration
ovrsmp = 16; %Oversampling parameter
fracSpace = 2; %Fractional spacing parameter in sampling received signal, use even numbers only

%Gaussian filter parameters
bandwidthTime = 1/L; %BT as defined by L
filterSamplesPerSymbol = 2;
filterSampleSpan = 1;

%Rss iteration number
iterRss = 100;

%Bit sequence
nOfBlocks = 1; %Number of data blocks
if uwLoop == 1
    UWLength = [50];
else
    UWLength = 2; %Length of unique word/training sequence //Needs to be larger than time dispersion of channel, no block interference //Only use even numbers
end

if enableCoding == 1
    dataLength = codeBlockSize;
else
    dataLength = 200; %Number of data symbols, set to 540 for LDPC coding
end

bitsSent = dataLength * nOfBlocks;
