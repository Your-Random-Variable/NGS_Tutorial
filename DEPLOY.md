# Publishing to GitHub Pages — step by step

Pick **one** of the three methods. Method A needs no software at all.
Everything in this folder is already configured and tested for GitHub Pages.

Your site will end up at:

```
https://<your-username>.github.io/ngs-tutorial/
```

---

## Method A — Upload in the browser (no command line)

**1. Create a GitHub account** at <https://github.com/signup> if you don't have one.

**2. Create the repository**
   - Click the **+** in the top-right → **New repository**
   - **Repository name:** `ngs-tutorial`
   - Set it to **Public** (Pages is free only for public repos on free accounts)
   - Do **not** tick "Add a README" — this folder already has one
   - Click **Create repository**

**3. Upload the files**
   - On the empty repo page click **uploading an existing file**
   - Open the `ngs-academy` folder on your computer
   - Select **all** items and drag them into the browser
   - Wait for every file to finish uploading (you should see ~66 files, including
     the `assets` folder)
   - Scroll down, click **Commit changes**

**4. Add the `.nojekyll` file** *(important — see note below)*
   - Click **Add file → Create new file**
   - Type exactly: `.nojekyll`
   - Leave the contents completely empty
   - Click **Commit changes**

**5. Turn on Pages**
   - Go to **Settings** (top of the repo) → **Pages** (left sidebar)
   - Under *Build and deployment*:
     - **Source:** `Deploy from a branch`
     - **Branch:** `main`, folder `/ (root)`
   - Click **Save**

**6. Wait ~1–2 minutes**, then reload the Settings → Pages screen. A green banner
   appears with your live URL. Click **Visit site**.

> **Why `.nojekyll` matters:** GitHub runs files through Jekyll by default, which
> ignores folders beginning with an underscore and can interfere with asset serving.
> The empty `.nojekyll` file switches that off. Drag-and-drop uploads often skip
> hidden dotfiles, which is why step 4 creates it manually.

---

## Method B — Git command line

Install git from <https://git-scm.com/downloads> if needed, then:

```bash
cd path/to/ngs-academy

git init -b main
git add -A
git commit -m "NGS Tutorial by Ankur"

# Replace <your-username> with your actual GitHub username
git remote add origin https://github.com/<your-username>/ngs-tutorial.git
git push -u origin main
```

Then: **Settings → Pages → Source: Deploy from a branch → main → / (root) → Save**.

If GitHub asks for a password, it wants a **Personal Access Token**, not your
account password: **Settings → Developer settings → Personal access tokens →
Tokens (classic) → Generate new token**, tick the `repo` scope, and paste the
token as the password.

### Updating the site later

```bash
git add -A
git commit -m "Describe what changed"
git push
```

Pages redeploys automatically within a minute or two.

---

## Method C — GitHub Actions (rebuilds the site for you)

Use this if you want to edit the Python sources in `src/` and let GitHub regenerate
the figures and HTML on every push. The workflow at `.github/workflows/pages.yml`
is already written.

1. Push the repo as in Method B.
2. Go to **Settings → Pages → Source:** choose **GitHub Actions** (instead of
   "Deploy from a branch").
3. Push any change. Watch it build under the **Actions** tab.

The workflow installs matplotlib + numpy, runs `makefigs.py`, `makediagrams.py`
and the five `part*.py` builders, then publishes the result.

---

## Verifying it worked

Once live, check these:

- [ ] Home page loads with the light theme and the sidebar
- [ ] Click into a chapter (e.g. **5. QC & trimming** or **16. Plant & crop genomics**)
- [ ] Figures appear (scroll down — they load lazily)
- [ ] Click a step in a flowchart; it expands
- [ ] The theme toggle in the top-right switches to dark and back

---

## Troubleshooting

| Symptom | Cause | Fix |
|---|---|---|
| **404 page not found** | Pages not enabled, or still building | Settings → Pages, confirm source/branch. First build takes 1–2 min |
| **Page loads but looks unstyled** | `assets/` folder wasn't uploaded | Check the repo shows an `assets` folder containing `style.css`, `app.js`, `fig/` |
| **Figures missing** | `assets/fig/` not uploaded | Confirm 30 `.svg` files are in `assets/fig/` |
| **Fonts look wrong / fall back to Times** | `assets/fonts/` not uploaded | Confirm 7 `.woff2` files are in `assets/fonts/` |
| **Some files ignored / odd behaviour** | Missing `.nojekyll` | Create it (Method A step 4) |
| **Changes don't show** | Browser cache | Hard-refresh: `Ctrl+Shift+R` (Windows) or `Cmd+Shift+R` (Mac) |
| **"Repository not found" on push** | Repo name/username typo | Re-check the `git remote add` URL |
| **Actions build fails** | Source set to branch instead of Actions | Settings → Pages → Source: GitHub Actions |

---

## Optional: custom domain

If you own a domain (e.g. `ngs.ankur.dev`):

1. Create a file named `CNAME` in the repo root containing only your domain.
2. At your DNS provider add a **CNAME record** pointing your subdomain to
   `<your-username>.github.io`.
3. **Settings → Pages → Custom domain**, enter the domain, and tick
   **Enforce HTTPS** once the certificate is issued.

---

## Notes

- The site is fully static — no server, database or build step is required at
  view time. It also still works by opening `index.html` directly from disk.
- All asset paths are **relative**, so the site works correctly whether it is served
  from a project subpath (`/ngs-tutorial/`) or a root domain.
- Total size is about 2 MB, far below GitHub's 1 GB repository soft limit and the
  100 GB/month Pages bandwidth allowance.
