# Cloud Rows

Look at a satellite picture of the sea on a windy day and you may see clouds lined up in long, neat rows, like a ploughed field. They're called **cloud streets**.

Textbooks explain them like this. The lowest layer of the air, which touches the ground, rolls over in long tubes. Clouds form where the air goes up, and gaps form where it comes down. The tubes should be wider when that layer is deeper, so the rows should be 2 to 6 times as far apart as the layer is deep.

Most of the evidence comes from single cases. I wanted to check it around the whole world, automatically. **I couldn't confirm the rule. But I could show when these rows form, and where they fall apart.**

![Where rows form and where they turn into patches](figures/r4_headline.png)

## How do you find stripes with a computer?

I use a **Fourier transform**. It takes a picture and asks: which regular patterns is it made of? If there are stripes, one pattern stands out, and you can read off the spacing and the direction.

Then I compared each set of rows with the depth of the air layer at that place and hour, taken from **ERA5**, a reconstruction of past weather.

Before each round, I wrote down my predictions and what would count as failing.

## Four rounds

**Round 1: my detector wasn't good enough.** I checked its finds by hand, and fewer than half were real cloud streets. The rest were other stripes. I'd decided in advance that it needed 70%, so I threw the results out.

**Round 2: neither was the weather data.** I trained a better detector. Then I compared the weather reconstruction with weather balloons. Its errors in the depth were as large as the differences I wanted to study. It's like measuring ants with a ruler that's off by a centimetre.

**Round 3: real measurements, still no rule.** I switched to two research campaigns where scientists had measured the air directly. The rows did not get wider with depth. In the tropics, though, the rows were typically 2.5 times as far apart as the layer was deep, right inside the textbook range.

**Round 4: a better question.** Instead of "how wide?" I asked "when, and where?". This gave my clearest result.

## What I found out

Picture freezing air flowing off the Arctic ice onto open water. At first it forms neat rows. As it travels, the sea warms it from below, the bubbling gets stronger, and the rows break up into patches called **cells**.

On 10 of 13 such days, the patches were further from the ice than the rows, typically by **157 km**.

Rows also came with stronger wind and gentler heating than patches, as the theory says. My exact version of that rule just missed the bar I'd set, so I count it as a fail.

## Try it yourself

```bash
git clone https://github.com/ralegionc/cloud-rows
cd cloud-rows
```

The scripts download satellite pictures and weather data from public sources. The order is in the [technical write-up](docs/TECHNICAL.md).

To see some rows yourself, open [NASA Worldview](https://worldview.earthdata.nasa.gov/) and look at the sea north of Norway on a cold day in March.

## What it can't tell you

- **The rule may still be true.** I showed that I couldn't see it with this data. That's different from showing it's false.
- **One person labelled the pictures.** When I labelled some twice, I didn't always agree with myself.
- **The Arctic measurements came from a station on the coast,** and the clouds were over the sea.

## Want the details?

The [technical write-up](docs/TECHNICAL.md) covers all four rounds, with every prediction, test and failure.
