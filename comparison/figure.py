"""Static SVG from the published counts. No external fonts or embedded tracker."""
from check import read, total, HERE


def figure():
    rows = read("context.csv")
    parts = ['''<svg xmlns="http://www.w3.org/2000/svg" width="960" height="446" viewBox="0 0 960 446" role="img" aria-labelledby="title desc">
<title id="title">How much surrounding sequence does DR-BERT see?</title>
<desc id="desc">For identical positions in 60 proteins the fraction above 0.5 drops from 42.1% to 3.3% as the input window increases.</desc>
<rect width="960" height="446" rx="16" fill="#102c39"/>
<g fill="#f7fafb" font-family="Arial, Helvetica, sans-serif">
<text x="42" y="48" font-size="26" font-weight="bold">Same 7,680 positions, different sequence context</text>
<text x="42" y="81" font-size="17" fill="#b9d1dc">60 human proteins  ·  residues 448 to 575  ·  128 positions per protein</text>
<g font-size="15" fill="#b9d1dc">
<text x="42" y="133">Input length</text><text x="198" y="133">Share above 0.5 in DR-BERT</text><text x="919" y="133" text-anchor="end">Positions</text></g>''']
    for i, n in enumerate((256,512,768,1022)):
        sub = [x for x in rows if x["context"] == n]
        hits, size = total(sub, "gt50"), total(sub, "n")
        y = 175 + 55*i
        parts.append(f'''<g font-size="21">
<text x="42" y="{y}">{n:,} aa</text>
<rect x="198" y="{y-14}" width="470" height="13" rx="6" fill="#36505c"/>
<rect x="198" y="{y-14}" width="{470*hits/size:.3f}" height="13" rx="6" fill="#75dfc1"/>
<text x="761" y="{y}" text-anchor="end" fill="#75dfc1" font-weight="bold">{hits/size:.1%}</text>
<text x="919" y="{y}" text-anchor="end" font-size="18">{hits:,} / {size:,}</text></g>''')
    parts.append('''<path d="M42 372H919" stroke="#53717a"/>
<text x="42" y="410" font-size="16" fill="#d2e3e8">The bars show prediction frequency. Accuracy requires a separate reference.</text>
</g></svg>''')
    return "\n".join(parts) + "\n"


if __name__ == "__main__":
    (HERE / "context.svg").write_text(figure())
