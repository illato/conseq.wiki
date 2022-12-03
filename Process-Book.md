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

# Entry 4: Peer Feedback - Alex
See “Data Processing” above.

* Line Graph
    * Sam Himes
        * What is the purpose of looking at all bins at same time (line graph)
    * Sam Himes
        * Draw confidence interval area and only color lines that come outside this std dev/etc.
    * John Stanley
        * Consider making y-axis be Std Dev which would spread data more
    * John Stanley
        * Consider adding dot/point selection
    * Sam Himes
        * Consider a slider to increase/decrease confidence intervals (e.g., if 99% confidence already has a bunch of lines colored, adjusting to 95% might reduce to a few that lines are colored. Maybe standard deviation instead 
            * (e.g., 1-std many lines colored, increase to 3-std and only a few are colored)
* Histogram/Bar Chart
    * John Stanley
        * Consider making y-axis be percent or adding second y for comparability among bins
* Radial/Tree
    * John Stanley
        * Be careful to avoid clutter
    * Sam Himes
        * Rotate on different selection
    * John Stanley/Sam Himes
        * Numbers of sum(count) in each insert/delete/mutate parent node if room


During peer feedback, we highlighted our difficulty in determining how to approach the global, multi-bin view. For this reason, we solicited as much feedback regarding the Line Graph as possible and John/Sam were happy to oblige, providing many plausible approaches we had yet to consider.

The primary obstacle with the global view is that, unlike the other views which are limited to one bin’s consensus sequence and error profile, the global view may have any number of bins’ consensus sequence error profiles.

In hindsight, after recent lecture material, their suggestions essentially boil down to integrating an analytic component into the view.

One implementation could be to add a global line with a confidence band along the nucleotide position and have an interactive component to adjust the extent of the band, using this as a filtering mechanism.

We will find out more as we progress through the implementation, but whatever the case, applying analytic methods will certainly be of value–even if the implementation differs slightly.

The only feedback regarding the implementation of the single-bin histogram/bar chart was comparability among bins, such as when switching between bins. The note here was to consider adding a second Y-axis that is based on percent rather than absolute magnitude. We intend to keep this in mind; however, if we find a decent solution to our global view implementation, this may be redundant.

Regarding the Radial/Tree view, the common concern was space constraints and clutter considerations. This will be one of our primary obstacles to achieving a clean feeling implementation; however, the suggestion to rotate the nucleotide sequence on selection of a different nucleotide position will help toward that end. In the case that a nucleotide position has already been selected and the tree for that location is expanded, selecting another position will collapse the existing tree, rotate the sequence, and expand the tree for the selection position in the same location the tree was previously.

This is a good idea and could give a grounded feel to the view that might otherwise be overwhelming and floating.

Sam and John provided excellent feedback, all of which we will keep in mind as we proceed.

# Entry 5: Focus + Context (Zoom) Functionality - Alex

![image14](https://user-images.githubusercontent.com/11773171/205399645-87b0efd8-ddd1-45e4-9dc0-197f95c11354.png)

When working with the focus-only sequence-error histogram, it was difficult to select nucleotide positions that were surrounded by higher error bars. This was one of the high value-added areas we wanted to address early on. Implementing a rescale of the X-axis on zoom would have been sufficient, but context would be lost while zoomed if we settled on this solution. For this reason, I implemented a zoom feature on the existing focus and added a context below. One additional benefit of the context view is the ability to move the brushed region to traverse the x-axis nucleotide position (rather than zoom out and/or click and drag repeatedly).

![image4](https://user-images.githubusercontent.com/11773171/205399681-c9934150-96dc-49da-ad27-81e8d0bcce76.png)

One difficulty was the existing transitions on the nucleotide error bars. Aesthetically pleasing transitions existed for the case where data is loaded in, such as when switching to another sequence bin. However, when traversing the X-axis using the context brush, the X-axis would move and the bars would lag behind by the transition duration. 

Upon investigating this, I found that I could mitigate the issue and resolve a performance issue with my initial F+C implementation. The MVP (minimum viable product) implementation of the F+C feature simply redrew the bars, which was highly inefficient. Selecting the appropriate rect elements and updating their x attribute was sufficient and reduced computational expense. 
While working in this part of the code, I also refactored the filtering of all data upon bin change for a 3x yield in processing expense. 

TODO: The filtering of sequences into bins could likely stand further improvement by creating a dictionary of bins that is sorted once. On launch, the default bin would be sorted immediately and the remaining bins can be asynchronously. Alternatively, we may be able to rollup the data by grouping by bin and then start/end/insert within bins. For the current single-bin view, the current implementation is not a hindrance, but as we implement the multi-bin view this issue may need to be addressed.

![image8](https://user-images.githubusercontent.com/11773171/205399750-3de7376f-3b72-438f-8b11-94b5564dfc2c.png)

TODO: In order to reduce complexity and maximize code reuse, the focus and context were placed into separate SVGs. Now that the implementation is fairly mature, we may be in a better place to re-evaluate if this is still the case. The focus and context are currently in a container that will allow them to flex, given enough room, which causes the behavior seen above. Simply adding a break element between them resolves the issue. So, if we want to stay with the current design, this validates that we can use simple CSS or HTML to mitigate the undesirable behavior.
 
![image10](https://user-images.githubusercontent.com/11773171/205399787-da2b4d3e-81ef-4c93-9948-488bf6b1b1ca.png)

# Entry 6: Sequence Text Highlighter - Caleb
This is more of a rough draft attempt - it does what I want it to do, but it doesn’t look… professional. Still mulling it over.

I wanted to include functionality that would highlight what a sequence looks like over a chosen section of the barchart. Each x-axis value has a corresponding nucleotide in the sequence, and in exploring the data one would want to know what that nucleotide is in addition to the surrounding nucleotides. You can click on it and see the subsequence in the table… but it doesn’t scratch the immediate itch of “what am I looking at right now?”

So I added the following functionality. A grey, transparent box runs along the bottom, highlighting the nucleotides depicted. Blue lines expand to the top, like a magnification illustration. And the given sequence is conveyed at the top.

<img width="521" alt="image16" src="https://user-images.githubusercontent.com/11773171/205399936-4ffe1c71-48cb-4900-81e2-a4df3db2897e.png">

This view is perhaps more clear when you zoom in substantially.

<img width="531" alt="image2" src="https://user-images.githubusercontent.com/11773171/205399984-26495f07-db8e-49f2-a769-e47048e59e06.png">

I feel like it’s still not very professional-looking, but am running out of ideas on how to chang that.

TODO: Review this functionality with peers/the TA. Does anyone have any ideas on how to make it look better?

# Entry 7: Multiple Histograms based on Error Type - Caleb

During our milestone meeting, the TA Tripti Agarwal recommended we have a new view for visualizing the distribution of error types across the histogram. After some discussion, it was decided to have an optional "multi-histogram" view - with a checkbox or button one could expand the current histogram view to see individual, error-type-specific histograms.

I opted to mimic the zoom context parameters for these histograms. The extra views wouldn't be clickable, nor full size - their primary function is simply to demonstrate how specific error types cluster (or fail to cluster) at various indices of the consensus in addition to providing a broad view of error type frequency. There also didn't include a y-axis for these extra histograms.

Original view, with the checkbox unchecked (default):

<img width="733" alt="Screen Shot 2022-12-02 at 3 35 15 PM" src="https://user-images.githubusercontent.com/11773171/205401372-8fde884b-9353-48ce-8b2b-d49b413fd148.png">

When checked, additional histograms below main histogram and zoom context:

<img width="729" alt="Screen Shot 2022-12-02 at 3 35 25 PM" src="https://user-images.githubusercontent.com/11773171/205401415-5dcf838a-d1b1-4c36-b91b-6a1a8bf2ab48.png">

Full view of additional histograms:

<img width="526" alt="Screen Shot 2022-12-02 at 3 35 35 PM" src="https://user-images.githubusercontent.com/11773171/205401457-f83c9133-dbdc-4ebc-ab6e-7cf42c3a7ccf.png">

# Entry 8 - Transition from PDF to Wiki - Caleb

We were having problems synchronizing changes to the process book in PDF/Word format, so we moved it and related documents to this wiki.

# Entry 9 - Adding Histogram Axis Labels - Alex and Caleb

We realized we almost finalized our project without labeling the axes, a grave sin in this course.

![convincing](https://user-images.githubusercontent.com/11773171/205458281-79ed2c16-ea4e-46b1-9526-e18a9b3247d6.png)

They are now labeled.

<img width="508" alt="Screen Shot 2022-12-03 at 12 22 32 PM" src="https://user-images.githubusercontent.com/11773171/205458200-4ff1362f-ddfc-4f18-a8aa-036a3b21097d.png">

# Entry 10 - Documentation and Code Hygiene - Alex

As our codebase grew, we modularized our code into descriptively named methods; however, formal documentation was lagging behind. I added language specific documentation to the `Barplot` and `SequenceTable` classes. This not only helps developers and reviewers get and stay oriented, but also populates intelli-sense or code-hints in many IDE's. Going through and adding formal documentation requires that you review the code within the scope you are documenting--and often the scopes it interacts with--to make sure you are documenting what it is actually doing. A benefit of this was that much of the codebase was reviewed and any outstanding TODOs could be revisited and any necessary cleanup could be performed.

# Entry 11 - Scrollable Sequence Table - Alex

One thing we noticed was that the sequence table was truncated at an error length of 20, with no indication that there were more errors present. Sorting the errors in the table by column would reveal this truncation, but in some scenarios the lack of an indication that there was more data could lead to potentially problematic conclusions. For this reason, we made the table have a fixed height and implemented the table such that an overflow in the Y axis makes the content scrollable. With this implementation, the user has an indication that there is more data from the appearance of a scroll bar. Additionally, the user can scroll through some of this content--though much scrolling would be arduous and the interactions that we implemented are directly aimed at reducing the need for this type of usage.

# Entry 12 - Web Page - Alex

I added a Build and Deployment to create a web page from our repository. One thing I found was that GitHub Pages filters some of the folders in your repository out of the folders that are an option to create a build for. So, I reorganized our codebase such that `index.html` was in the root of our repository and all of its dependencies were satisfied. Additionally, I added/updated the title, header, nav (links), and footer. I added a link to this Process Book from our web page, as well as adding a link for our Demo Video. 

![image](https://user-images.githubusercontent.com/93744440/205467285-cf29e58e-f85b-414f-a1b0-89e76f55ac34.png)

You can find our deployment [here](https://illato.github.io/conseq/).

