%LDPC Channel Coding 
crc = nrCRCEncode(randomIntegers, codingInfo.CRC);
cbs = nrCodeBlockSegmentLDPC(crc, codingInfo.BGN);
randomIntegers = nrLDPCEncode(cbs, codingInfo.BGN);

a=1;