# GenomicsInsight — Business Model & Pricing Strategy

## The core principle

**Charge for convenience, not capability.**

The tool itself is open source and free. Researchers with 20 minutes to set it up
get everything for nothing. Researchers who want zero setup, team features, or
enterprise compliance pay. This is how Grafana, Metabase, and Hugging Face built
massive businesses.

---

## Who pays and why

### Tier 1 — Students and independent researchers (free)
They install it locally, use the free LLM APIs, and share it with their lab.
This is your growth engine. Every student who uses GenomicsInsight in their PhD
is a future PI who buys the Lab or Enterprise plan.

**What to give them:** Everything. Full pipeline, PDF reports, AI chat, UMAP,
cell types. No artificial limits on the open-source version.

**Why they share:** It saves them hours per dataset. Bioinformatics tools spread
through citations, lab Slack channels, and Twitter threads. One viral post on
r/bioinformatics or Biostars is worth more than any ad campaign.

---

### Tier 2 — Academic labs ($99/month, Lab plan)
A PI with 5–10 lab members who wants a shared workspace where everyone
can see each other's analyses. No one wants to manage a Python environment
for 8 people. They pay for the managed hosted version.

**What to charge for:**
- Hosted (no install, always updated)
- Shared workspace — one account, multiple users
- Analysis history — go back to any previous result
- Priority model routing — Gemini first, always, no rate limit fallback

**Realistic conversion:** If 1,000 researchers use the free version,
30–50 labs will convert to the Lab plan. At $99/month that's $3,000–$5,000
monthly recurring revenue. Enough to cover your API costs and your time.

---

### Tier 3 — Hospitals and pharma (Enterprise, custom pricing)
This is where the real money is. A pharma company running scRNA-seq on
clinical trial samples cannot use any cloud tool — legal, not preference.
They need on-premise deployment with audit logging and guaranteed data isolation.

**What to charge for:**
- On-premise Docker deployment (they manage their own server)
- Ollama local LLM — zero data leaves the building
- Audit log for regulatory compliance (GxP, 21 CFR Part 11)
- Annual contract, not monthly

**Realistic pricing:** $5,000–$20,000/year per institution.
You only need 3–5 enterprise customers to build a sustainable business.
This takes longer to close (6–12 month sales cycle) but once signed,
they renew every year.

---

## Pricing tiers

```
┌─────────────────┬──────────┬──────────────┬──────────────┬───────────────┐
│                 │ Open     │ Pro          │ Lab          │ Enterprise    │
│                 │ Source   │              │              │               │
├─────────────────┼──────────┼──────────────┼──────────────┼───────────────┤
│ Price           │ $0       │ $29/mo       │ $99/mo       │ Custom        │
│ Users           │ 1        │ 1            │ Up to 10     │ Unlimited     │
│ Hosting         │ Self     │ Cloud        │ Cloud        │ On-premise    │
│ Analyses        │ Unlimited│ Unlimited    │ Unlimited    │ Unlimited     │
│ PDF reports     │ ✓        │ ✓            │ ✓            │ ✓             │
│ AI chat         │ ✓        │ ✓            │ ✓            │ ✓             │
│ History         │ Local    │ 90 days      │ 1 year       │ Unlimited     │
│ Team workspace  │ ✗        │ ✗            │ ✓            │ ✓             │
│ Priority models │ ✗        │ ✓            │ ✓            │ ✓             │
│ Offline mode    │ ✓        │ ✗            │ ✗            │ ✓             │
│ Audit log       │ Local    │ ✗            │ ✗            │ ✓ (GxP)       │
│ SLA             │ ✗        │ ✗            │ ✗            │ ✓             │
│ Support         │ GitHub   │ Email        │ Priority     │ Dedicated     │
└─────────────────┴──────────┴──────────────┴──────────────┴───────────────┘
```

---

## Revenue model — realistic 12-month projection

### Conservative scenario (Month 1–12)

```
Month 1–3:   Launch + community building
             Users: 200 free, 0 paid
             Revenue: $0
             Focus: GitHub stars, Biostars posts, YouTube tutorial

Month 4–6:   First paying users
             Users: 800 free, 5 Pro, 2 Lab
             Revenue: $5×$29 + 2×$99 = $343/mo
             Focus: fix bugs, add CSV support, respond to every issue

Month 7–9:   Word of mouth kicks in
             Users: 2,000 free, 15 Pro, 8 Lab, 1 Enterprise (pilot)
             Revenue: $15×$29 + 8×$99 + $500 = $1,727/mo
             Focus: enterprise pilot, Docker stability, team features

Month 10–12: First real revenue
             Users: 5,000 free, 30 Pro, 20 Lab, 2 Enterprise
             Revenue: $30×$29 + 20×$99 + $2,000×2 = $6,850/mo
             Annual run rate: $82,200
```

### What makes this realistic
- Bioinformatics tools spread fast through academic networks
- scRNA-seq is used in thousands of labs worldwide
- No comparable free tool exists with this feature set
- Your social media channels are already built
- PDF report + cell type annotation are immediate value — no learning curve

---

## Go-to-market: the exact launch sequence

### Week 1 — GitHub launch
1. Push to GitHub with complete README
2. Add screenshots and a GIF of the pipeline running
3. Write a clear `INSTALL.md` — make setup as simple as possible
4. Post on r/bioinformatics: "I built a free local scRNA-seq analyzer with LLM
   cell type annotation — open source, no cloud required"

### Week 2 — Community posts
5. Post on Biostars: "Tool: GenomicsInsight — automated scRNA-seq QC and
   cell type annotation with free LLMs"
6. Post on SEQanswers (bioinformatics forum)
7. Share on Twitter/X with a UMAP screenshot and the PDF report
8. Post on your LinkedIn with the full story — how you built it, why,
   what problem it solves

### Week 3 — YouTube tutorial
9. Record 5-minute demo: open the UI, upload pbmc3k.h5ad, run the pipeline,
   show the UMAP + cell types + PDF download
10. Title: "Free AI-powered scRNA-seq analysis — cell types in 60 seconds"
    (searchable title — this is what researchers Google)
11. Pin the GitHub link in the description

### Week 4 — Outreach
12. Email 10 bioinformatics professors whose lab pages mention scRNA-seq.
    Keep it one paragraph: "I built this, here's the GitHub, would love your
    feedback." No pitch, no ask.
13. Submit to awesome-bioinformatics GitHub list
14. Submit to Bioconductor community newsletter

---

## The one number to track

**Weekly active users.** Not downloads, not GitHub stars, not page views.

A researcher who uploads a file and gets a result is a real user. When you reach
100 weekly active users, you have a product. When you reach 500, you have a
business. Everything else is noise.

---

## Costs to operate

```
Phase 1 (0–100 users, self-hosted only):
  LLM API costs:    $0 (free tier handles all development traffic)
  Hosting:          $0 (users run it themselves)
  Domain:           $12/year
  Total monthly:    ~$1/month

Phase 2 (first paying users, hosted version):
  VPS (Hetzner):    $20/month (handles 50 concurrent users)
  LLM APIs:         $30–50/month (Gemini, Groq — paid tiers)
  Domain + SSL:     $2/month
  Total monthly:    ~$70/month
  Break-even:       3 Pro users ($87/month)
```

The business is profitable from the very first Lab customer.

---

## What to build next (in priority order)

1. **CSV / 10x MTX support** — opens the tool to users without h5ad files
2. **Waitlist email capture** — start building the mailing list now
3. **Analysis sharing** — shareable link to results (drives viral growth)
4. **Differential expression** — most-requested feature after cell typing
5. **Hosted version** — only when you have 20+ people asking for it
6. **Stripe integration** — only when you have people offering to pay

Do not build the hosted version before you have paying users asking for it.
Do not integrate Stripe before someone says "I want to pay, how?"

---

## The honest reality

Building a profitable bioinformatics SaaS is possible from zero.
BioRender ($4B valuation) started as a side project.
Benchling ($6B) started as a free lab notebook.

GenomicsInsight has a real differentiation — local, free, LLM-powered,
with a privacy story that opens hospital and pharma doors no cloud tool
can open. That's a genuine moat.

The path is: build trust in the community → convert 1% to paying →
reinvest in the product → expand to enterprise.

It will take 12–18 months to reach meaningful revenue. That is normal
for developer tools targeting a niche scientific market. The market is
real, the pain is real, and you have a working product.

**Start with GitHub. Everything else follows.**
