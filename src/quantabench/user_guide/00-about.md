---
title: About this guide
order: 0
keywords: help, user guide, methods guide, manual, documentation, search, find
---

This is QuantaBench's User guide: how to do things in the app, task by task. It covers installing and starting
QuantaBench, the workspaces, running jobs, the computers that run them, the settings, what to do when something goes
wrong, and the files QuantaBench writes. Start with [Getting started](10-getting-started.md).

## The User guide and the Methods guide

QuantaBench has two guides, both in the Help menu:

- **Help > User guide...** (this guide) is about *using* the app: where things are, what a command does, how to get
  a result and where to find it afterwards.
- **Help > Methods guide...** (F1; ⌘? on macOS) is the science reference: what each method, conformer search,
  functional, basis set and solvent model is, what it is good and bad at, what it corrects and what it costs. Every
  choice in the Pipeline dock has a "More…" link to its entry, and the same text is in
  [docs/METHODS.md](../../../docs/METHODS.md).

This guide links to the Methods guide where a choice needs explaining (for example,
[how the conformers are ranked](methods:conformer-ranking)), and to the longer documents in the repository's `docs`
folder, which open on GitHub in your web browser.

## Finding your way

- The list on the left is the table of contents: the chapters in order, each with its sections.
- After a value? [How do I calculate ...?](25-how-do-i-calculate.md) has one recipe per property.
- **Search** (the box above the list) looks through every chapter's title, keywords and text. The list keeps the
  chapters and sections that match, the page lists them with a line of their text, and Enter opens the first.
- **Find in page** is the bar under the page: Ctrl+F (⌘F on macOS) puts the cursor there, Enter goes to the next
  match and Shift+Enter to the previous one, and every match on the page is highlighted.
- Settings > Controls can give Help > User guide... a key, and Find another one (the action *Find in the Methods
  guide or the User guide*).
- On the command line, `quantabench-cli guide` lists the chapters, `quantabench-cli guide 10` (or `guide
  getting-started`) prints one, and `quantabench-cli guide --search "run folder"` searches them.
