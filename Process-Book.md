# Entry 1: Data Processing - Caleb
In my Python work code, I included the following function. It finds the differences between two sequences and returns them in a `(<start index>, <end index>, <insert>)` format. Each tuple indicates a change necessary for updating the first sequence (generally the consensus sequence) to look like the second sequence. This can be done by replacing whatever lies between the start/end index of the string with the insert string.

This function relies on the PairwiseAligner object from biopython.
```
from Bio.Align import PairwiseAligner

def find_aligned_differences(seq1, seq2):

    aligner = PairwiseAligner()
    alignments = aligner.align(seq1,seq2)
    indices = alignments[0].aligned
    a_idx, b_idx = list(indices[0]), list(indices[1])
    a_idx.insert(0, (0,0))
    b_idx.insert(0, (0,0))
    a_idx.append((len(seq1),len(seq1)))
    b_idx.append((len(seq2),len(seq2)))

    diffs = []

    for i in range(len(a_idx)-1):
        start = a_idx[i][1]
        end = a_idx[i+1][0]
        insert = seq2[b_idx[i][1]:b_idx[i+1][0]]
        if start == end and len(insert)==0: continue
        diffs.append((start, end, insert))
    return diffs
```

For the purposes of this project, I include with each tuple the bin number and sequence identifier, as previously described, and save them to a csv file.

# Entry 2: Barplot Histogram - Caleb
We’ve already put together a bar chart for homework 3, and I relied largely on my previous code and the solution code provided by the TAs to make an initial barchart. I kept the barchart in its own file, separate from the `setup.js` where I preprocessed the data. The data was grouped by the “start” index for each error - so it’s a bit generalized, a flaw that will be covered by the table.

<img width="511" alt="image5" src="https://user-images.githubusercontent.com/11773171/205398316-cd734e6f-6d26-420a-abcc-09b6add1f4fd.png">

I made the graph interactive in two ways. One, lines turn grey in a mousover event, and turn back to black after a mouseout event. See the tallest peak below for an example.

<img width="511" alt="image6" src="https://user-images.githubusercontent.com/11773171/205398362-1c15a513-eb01-43c4-a702-36edb2177a85.png">

Second, when a bar is clicked, it turns red. Clicking on a red bar will turn it black again. The intent is to filter the table by the selected bars, but for now I just added the coloring functionality. I highlighted a few just to illustrate.

<img width="486" alt="image3" src="https://user-images.githubusercontent.com/11773171/205398406-56f627a7-f52b-4e86-9777-319cb4a85686.png">

TODO: I still need to label the axes. The y-axis is an error count, and the x-axis is nucleotide position.
TODO: There’s a gap between the last nucleotide (~1320) and the end of the graph. It should go right to the end.

TODO: I notice some of the red bars in the above example are semi-hidden by black bars - they don’t quite make it to the x-axis. I should probably adjust that so that smaller ones are more visible. 
