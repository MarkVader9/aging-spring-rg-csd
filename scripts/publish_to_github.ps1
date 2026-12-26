<#
.SYNOPSIS
    Runs verification tests and publishes or updates aging-spring-rg-csd on GitHub (SHA-256 ready).
.DESCRIPTION
    Run from inside the root aging-spring-rg-csd folder.
    Supports both initial repository initialization (defaulting to SHA-256) and incremental update commits.
.EXAMPLE
    .\scripts\publish_to_github.ps1
.EXAMPLE
    .\scripts\publish_to_github.ps1 -SkipTests -CommitMessage "Fix SHA-256 CI checkout and inline LaTeX"
#>

param(
    [string]$GitHubUser    = "MarkVader9",
    [string]$RepoName      = "aging-spring-rg-csd",
    [string]$ObjectFormat  = "sha256",
    [string]$CommitMessage = "Fix SHA-256 CI checkout (actions/checkout@v6) and GFM inline LaTeX rendering",
    [switch]$SkipTests
)

$ErrorActionPreference = "Stop"

# Ensure execution from repo root even if invoked from scripts/
$ScriptDir = Split-Path -Parent $MyInvocation.MyCommand.Path
$RepoRoot  = Split-Path -Parent $ScriptDir
Set-Location $RepoRoot

if (-not $SkipTests) {
    Write-Host "[1/4] Running verification test suite (unittest)..." -ForegroundColor Cyan
    python -m unittest discover -s tests -v
    if ($LASTEXITCODE -ne 0) {
        throw "Unit tests failed (exit code $LASTEXITCODE). Install dependencies with 'pip install -r requirements.txt' or rerun with -SkipTests."
    }
}

if (-not (Test-Path ".git")) {
    Write-Host "[2/4] Initializing Git repository ($ObjectFormat) on branch 'main'..." -ForegroundColor Cyan
    git init --object-format=$ObjectFormat -b main
    if ($LASTEXITCODE -ne 0) { throw "git init failed." }
} else {
    Write-Host "[2/4] Existing Git repository detected in $RepoRoot" -ForegroundColor Cyan
}

Write-Host "[3/4] Staging and committing repository files..." -ForegroundColor Cyan
git add -A
$Status = git status --porcelain
if (-not [string]::IsNullOrWhiteSpace($Status)) {
    git commit -m $CommitMessage
    if ($LASTEXITCODE -ne 0) { throw "git commit failed. Check git config user.name and user.email." }
} else {
    Write-Host "No new file changes to commit." -ForegroundColor Yellow
}

$RemoteUrl = "https://github.com/$GitHubUser/$RepoName.git"
$ExistingRemote = git remote 2>$null
if ($ExistingRemote -contains "origin") {
    git remote set-url origin $RemoteUrl
} else {
    git remote add origin $RemoteUrl
}

Write-Host "[4/4] Pushing to $RemoteUrl ..." -ForegroundColor Cyan
git push -u origin main
if ($LASTEXITCODE -ne 0) { throw "git push failed." }

Write-Host "`nDone! Repository updated at: https://github.com/$GitHubUser/$RepoName" -ForegroundColor Green
