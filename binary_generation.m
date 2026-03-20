%Bit sequence generation

%Replace zeroes with -1
for i = 1:length(uniqueWord)
    if uniqueWord(i) == 0
        uniqueWord(i) = -1;
    end
end


%Generate random binary data as matrix of size nOfBlocksXdataLength

for i = 1:nOfBlocks
    randomIntegers = randi([0, alphabetSize-1], dataLength, 1);
    binaryData = randomIntegers;
    if enableCoding == 1
        %channelCoding;
        randomIntegers = nrLDPCEncode(randomIntegers, 1);
    end
    %Replace zeroes with -1
    dataSequence = zeros(1, length(randomIntegers));
    for k = 1:length(randomIntegers)
      if randomIntegers(k) == 0
           randomIntegers(k) = -1;
      end
    end
    dataSequence(i, :) = transpose(randomIntegers); 
end

%Concatenate unique word to the beginning of each data sequence

uwMatrix = []; %initialize matrix with zeros
for i =1:nOfBlocks
    uwMatrix = vertcat(uwMatrix, uniqueWord);
end
uwAndData = horzcat(uwMatrix, dataSequence); %Append data after unique word

%Add dummy symbols to deal with filter length, make sure that it does not
%affect the phase state of the signal
dummySymbols = repmat([1, -1], nOfBlocks, 1);
uwAndData = horzcat(dummySymbols, uwAndData);
uwAndData = horzcat(uwAndData, dummySymbols);
%uwAndData = ones(1, 20); %Test sequence





