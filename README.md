# Video Transmission over Noisy Channels

A MATLAB simulation for COMM 604 (Channel Coding). It sends a video through a binary symmetric channel and compares how well different convolutional codes protect it.

## What it does

1. Reads `highway.avi`, turns each frame into a bit stream, and sends it through a BSC with error probability p = 0.01 and p = 0.1.
2. Runs the same bits through each coding scheme, then decodes them with a hard-decision Viterbi decoder (traceback depth 34):
   - No coding
   - Convolutional codes with rates 1/2, 1/3, 1/4 and 2/3
   - The rate 1/2 code punctured to rates 8/9, 4/5 and 2/3
3. Turns the decoded bits back into frames and writes one output video per scheme and per p value (for example `conv_1_2_p0.10.mp4`), so you can compare them side by side.

`BER.fig` and `THROUGHPUT.fig` plot the bit error rate and throughput for the different codes.

## Running it

You need MATLAB with the Communications Toolbox (for `convenc`, `vitdec`, `bsc` and `poly2trellis`).

1. Put `highway.avi` in the same folder. It isn't in the repo.
2. Run `project_with_both_Pe.m`.

## Files

| File | What it is |
| --- | --- |
| `project_with_both_Pe.m` | The full simulation |
| `BER.fig`, `THROUGHPUT.fig` | Result plots |
| `Report.pdf` | Our report |
| `Project 4.pdf`, `MS_1.pdf`, `MS_2.pdf` | Course briefs |
| `Conv_codes.pdf`, `Helping slides.pdf`, `useful commands.txt` | Course material we used |
| `Screenshot (51).png`, `Screenshot (52).png` | Screenshots of the results |
