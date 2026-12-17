function Comodulogram =MIMA(AmpFreqVector,PhaseFreqVector, AmpFreqTransformed,PhaseFreqTransformed,AmpFreq_BandWidth,PhaseFreq_BandWidth,position)

'Comodulation loop'
Comodulogram=single(zeros(length(PhaseFreqVector),length(AmpFreqVector)));

counter1=0;
for ii=1:length(PhaseFreqVector)
counter1=counter1+1;

    Pf1 = PhaseFreqVector(ii);
    Pf2 = Pf1+PhaseFreq_BandWidth;

    counter2=0;
    for jj=1:length(AmpFreqVector)
    counter2=counter2+1;

        Af1 = AmpFreqVector(jj);
        Af2 = Af1+AmpFreq_BandWidth;
        [MI,MeanAmp]=ModIndex_v2(PhaseFreqTransformed(ii, :), AmpFreqTransformed(jj, :), position);
        Comodulogram(counter1,counter2)=MI;
    end
end
