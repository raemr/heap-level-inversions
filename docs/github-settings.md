# Repository settings

The connected GitHub App cannot administer branch protection. These settings
must be applied by a repository administrator; adding workflow YAML does not
activate branch protection. Current main was unprotected at migration inspection.

After the PR workflows have run and their check names exist, open repository
Settings > Branches (or Rules > Rulesets), target main, and configure:

- Require a pull request before merging; preserve owner ability to merge reviewed
  solo work without inventing a second human reviewer.
- Require status checks and branches up to date: verify-protocol,
  verify-inversions, verify-repair, verify-xy, verify-review, verify-artifacts,
  verify-papers. Select the names actually emitted by the first workflow run.
- Block force pushes and branch deletion; apply rules to administrators where
  supported. Keep any bypass list narrow and explicit.
- Enable automatic deletion of merged task branches if desired. Do not delete
  the historical research branches until their unique contents are accounted for.

No workflow should commit directly to main. Generated artifacts are reviewed in
PRs or downloaded from workflow runs. CI proves neither a theorem nor novelty.

ChatGPT instructions require a separate setting change: copy
chatgpt-project-instructions.md into the Project's instructions. This repository
cannot automatically inject instructions into unrelated chats or other Projects.
