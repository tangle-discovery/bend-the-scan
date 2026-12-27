# How a row gets in

`frontier.jsonl` holds what two working lives know about this machine, and what we could not find an answer to. One JSON object per line:

- `id`, `kind`: craft, settled, disputed, lost or open
- `claim`: one plain sentence, short words
- `who`, `when`: the first person we could trace it to; say "earliest we found" when that is all it is
- `how_found`: the failure or the accident, told as a story in one to three sentences
- `physics`: why it is so
- `model`: `{says: agrees | disagrees | cannot say, number, file}`. Run something small if our code can reach it. "Cannot say" needs the reason
- `source`: `{title, url, page, quote, language, seen}`. `quote` is copied letter for letter from a document we opened, at most 40 words; for other languages add `translation`. `seen` is "full text" or "abstract"
- `sides`: for disputed, both at their strongest, each with its own source, and `separates`: the calculation that would decide
- `tried`, `stopped_by`, `would_settle`: for open
- `where`: the part or moment of the machine it belongs to
- `why_not_common`: how far an ordinary search gets, and what it misses

## What the kinds mean

Set after independent readers opened the source of every row (24 December). Three of seventeen held as written; the rest were rewritten.

- **settled** or **craft**: true and still known. Old is not lost.
- **lost**: we looked in a modern textbook and in recent papers and it is not there.
- **disputed**: two people contradict each other about the same thing. Two builders who each solved it their own way are not a dispute.
- **open**: we searched for the answer and did not find it. Say what was searched.
- Never "the first", "nobody", "always" unless the source says so.
- What the source says and what we worked out stay apart. Our own sums are called ours.
- If the source gives its reason, that reason is given, not a better-sounding one.

## When a row fails

A row fails if the quote cannot be found in the opened document, if a first-page web search gives it, or if a person who spent a life on these machines would shrug. A search engine's summary is never a source. An empty row is better than a false one.
