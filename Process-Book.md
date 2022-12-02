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

# Entry 3: Table - Caleb
I wrote up some basic table code. The table has 5 columns, namely the nucleotide index, the error type, the frequency, an unlabeled description column, and the sequence comparison. All table values are text-based, but I did some tricky coloring for some of them. Data was grouped by [start, end, insert] values, and each row indicates a group.

First, the nucleotide index would just indicate the start index of a group. This is a bit generalized - for example, if a deletion took out the three nucleotides after the start index, the credit would still go to the first one. I don’t see a way around that.

Second, the error type. I used the following code to determine if each value was a mutation, deletion, or insertion. I made a color scale for these three values. 

```
  determineErrorType(d){
    if (d.start === d.end) {return 'insertion';}
    else if (d.insert.length !== 0) { return 'mutation';}
    else {return 'deletion'};
  }
```

I haven’t found any edge cases where this function misassigns an error type, but I’ll keep an eye out.

Third, frequency. This is just the number of values in each group, pretty straightforward.

Fourth, sequence comparison. This was tricky - I wanted to highlight the difference between the consensus sequence and the read sequence, preferably altering the color so it matched the error type. I also needed to split each group into two rows so one sequence was right over the other, leaving the other column values blank in the second row, aside from the unlabeled column that distinguishes consensus from binned sequence. The letters of the sequences also needed to be the same width so you could have a 1:1 view of each nucleotide comparison.

Ultimately, I got it to work. The sequence text wound up being three `<tspan>` objects, with the middle `<tspan>` colored by error type. I used a font that had identical character widths.

<img width="695" alt="image12" src="https://user-images.githubusercontent.com/11773171/205398823-12c80b32-ec23-4f81-ad13-31840a7bfd42.png">

I also included sorting functionality for all the labeled columns.

<img width="697" alt="image15" src="https://user-images.githubusercontent.com/11773171/205398876-cc0b506f-afe0-4918-9c0f-8aac9c1bbff7.png">

And, lastly, I created a constant object that would be shared between the barplot, setup, and table files. When one clicks on a bar in the barchart, in addition to highlighting in read it also filters the table to only include values from highlighted bars.

![image14](https://user-images.githubusercontent.com/11773171/205398928-9c0d83ae-47b8-4c01-a54c-114a3af98bd3.png)

TODO: I never did make a great line division between grouped rows. I have a small one that only reaches to the end of the first column, and it works, but it would probably work better if I could make it run entirely across.

TODO: On that note, the spacing still feels off to me. Maybe center the text everything, just like the header? Increase the width of the unlabelled column and decrease it for Frequency? Something to chew on.

TODO: It’s not necessary, but I couldn’t get the up/down sorting arrows to appear like we did for homework 4. That would be a benefit to the table.
