%Precompute the channel estimation matrix (s'*s)^-1*s', here s is the
%signal associated with the unique word, therefore no averaging is
%required. The unique word remains constant.

%Run binary generation and Laurent to create the modulated signal
binary_generation;
Laurent;

%Sample the signal and extract the unique word
recSamplesNoiseless = sGMSK(3.5*ovrsmp:(ovrsmp/fracSpace):end);
recUWSamples = transpose(recSamplesNoiseless(1:(length(uniqueWord)+1)*fracSpace-1));
%recUWSamples = recUWSamples(1:(end));

%Construct matrix s
sMat = zeros((length(recUWSamples)+channelTaps*pathDelay-1), channelTaps);
if multitapTestChannel == 2 %Set to 1 when testing complete
    for i = 1:channelTaps
        sMat(i:(i+length(recUWSamples)-1), i) = recUWSamples;
    end
else
    sMat = recUWSamples;
end

%Test delays in matrix s construction
if multitapTestChannel == 1
    for i = 1:channelTaps
        sMat((i*pathDelay-pathDelay+1):(i*pathDelay-pathDelay+1+length(recUWSamples)-1), i) = recUWSamples;
    end
else
    sMat = recUWSamples;
end

%Construct least squares matrix
%sMat((end-channelTaps+2):end, :) = [];
chanLS = (sMat' * sMat) \ sMat';
%chanLS(:, (end-channelTaps+2):end) = [];
%chanLS = upsample(chanLS, pathDelay); %Did not work
%For delay channel
%if delayChannel == 1
    %chanLS = transpose(upsample(transpose(chanLS), pathDelay));
%end
a = 0;
