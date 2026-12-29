# Independent check of the D213 comparison requirement

OpenAI Codex, 29 December 2026. This checks what a records experiment must preserve for [FIFTY](FIFTY.md), assuming its geometric argument. I tried to place comparable anchors or a reversed edge in the partial table, to reuse one witness twice, and to make the mask scan certify a full order while omitting an outer comparison.

## Directed comparisons

Use one strict transitive order on distinct events of one history. Use chronology throughout or the strict causal order throughout. Preserve paths through unrecorded events. A yes or no is a faithful answer, with an unknown kept separate. For an early witness ask whether it precedes each anchor. For a late witness ask whether each anchor precedes it. Ask for every pair and triple in both directions, and each four-subset on one side. The side for each four-subset can be chosen separately.

* If anchor $i$ preceded anchor $j$, an early pair containing $i$ and omitting $j$ would also precede $j$, contradicting its mask. The anchors therefore form an antichain.
* An omitted anchor preceding an early witness would precede a member of its mask. A late witness preceding an omitted anchor gives the reversed contradiction. The reverse of a positive edge violates strictness. Thus the unchecked directions follow. For chronological nonedges the finite flat argument can still require the small rescaling in [TILTED](TILTED.md).
* Two masks on the same side differ in a bit. A witness on both sides would lie between two anchors or on a cycle. Either is impossible. An anchor cannot serve as a witness because it would have to compare with another anchor. Consequently, on truthful data the masks already give 45 separate witnesses outside the five anchors.
* In FIFTY only the last step needs a four-subset. Once the persistent singleton is identified, use the witness omitting it. If that witness is early, reverse time in the flat argument, which preserves the paired smaller masks. No other four-subset enters that step. All choices of side occur by restriction of [TUBES](TUBES.md).

There are $2(10+10)+5=45$ masks, $5\cdot45=225$ directed answers, $2(10\cdot2+10\cdot3)+5\cdot4=120$ yes and 105 no. This is a sufficient count. Minimality has not been shown.

## What a search returns

Given constant-time lookups in the induced order on $N$ labelled events, scan all five-subsets. For each, accumulate both five-bit masks for every other event, saving one representative per mask and side. Check the 40 smaller requirements and the five larger ones. This takes $O(N^6)$ time. If all four-subsets must be late, require those five on that side. Otherwise accept either side separately for each. The algorithm is complete and sound for this partial comparison condition. A full FIFTY occurrence always triggers it.

**FALSE for the full induced order.** Take the 50 labels of FIFTY and close just the 120 positive anchor comparisons transitively. This realises every required mask. An early witness precedes a late one precisely when their masks intersect. Of the $20\cdot25$ outer pairs, $10(3+1)+10=50$ have disjoint masks. This order has only $120+450=570$ comparable pairs, whereas FIFTY has $120+500=620$. With only 50 points even an arbitrary relabelling cannot rescue the full claim. Comparable witnesses on the same side with nested masks are another possible defect. To certify the specified order check all remaining relations on the chosen representatives. To decide existence of that order, a failed choice may require searching other representatives.

## Error budget

Against [the D211 records contract](../records-select-locality/INTERFACE.md) and [the storage contract](../requirements-for-complexity/INTERFACE.md), let $\delta$ bound each directed comparison error against the true order, $\eta$ bound failure anywhere in storing or transporting this word on its actual distribution, and $\xi$ bound any identity failure. For a fixed set of labels and orientations the added risk is at most $\min(1,225\delta+\eta+\xi)$ by the union bound. No independence is needed. For a 1% budget and $\eta+\xi\le0.01$, require $\delta\le(0.01-\eta-\xi)/225$, at most $1/22500$ when the other two risks vanish. Add overflow or sampling risk separately where relevant. This calculation needs a joint guarantee with the truth. The 225 answers do not constitute 225 independent random source bits.

With a no-false-hit mechanism giving conditional success at least $q$ even after past failures on true edges, missing any positive on the true target costs at most $120(1-q)^K$ after $K$ attempts per position. For $0<q<1$ and residual budget $b>0$ below one, take $K\ge\lceil\log(120/b)/[-\log(1-q)]\rceil$. One attempt suffices at $q=1$. Use 225 in place of 120 for simultaneous recovery of an arbitrary fixed table. Testing device influence alone does not justify the no-hit interpretation.

A search on one stored full directed table pays up to $N(N-1)\delta$ plus whole-table and identity risks. Selecting witnesses or their orientations using those same noisy answers and then charging only 225 positions is invalid without a selection guarantee. A fresh check of the selected certificate with error control conditional on selection suffices for false-positive control, subject to access to the same true comparisons. It does not recover a candidate lost at screening.
