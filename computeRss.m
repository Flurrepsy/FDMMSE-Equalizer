%Precompute Rss



%Collect iterRss number of rows of L*B to sampleMatrix, use j as index,
%because i and k are used in binary_generation and Laurent
    
    binary_generation;
    Laurent;
    recSamples = sGMSK(3.5*ovrsmp:(ovrsmp/fracSpace):end); %3.5 discards first two samples as dummies, fractionally spaced
    sampleMatrix = zeros(iterRss, length(recSamples(1:end-1)));
    
for Rssi = 1:iterRss
    binary_generation;
    Laurent;
    recSamples = sGMSK(3.5*ovrsmp:(ovrsmp/fracSpace):end); %3.5 discards first two samples as dummies, fractionally spaced
    recDataSamples = recSamples((((length(uniqueWord)+1)*2)-1):(end-1));
    sampleMatrix(Rssi, :) = recSamples(1:end-1); %RecDataSamples
end


%Calculate autocorrelation of each row in sampleMatrix%autocorrMatrix = 0;
 autocorrMatrix = zeros(iterRss, 2 * length(recSamples(1:end-1)) -1);
for Rssi = 1:iterRss
    autocorrMatrix(Rssi, :) = xcorr(sampleMatrix(Rssi, :));
end

%Pick out latter correlation indeces
corrIndex = round(length(autocorrMatrix(1, :))/2);
autocorrMatrixb = autocorrMatrix(:, (corrIndex:end));

%Average autocorrelations by summing and dividing by iterRss
autocorrMatrix = sum(autocorrMatrixb);
avgAutocorrVec=   autocorrMatrix / iterRss;
%avgAutocorrVec(end) = [];
