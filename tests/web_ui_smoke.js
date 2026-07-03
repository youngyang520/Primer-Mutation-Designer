const assert = require("assert");
const path = require("path");
const { pathToFileURL } = require("url");

let chromium;
try {
  ({ chromium } = require("playwright"));
} catch (error) {
  console.log("web UI smoke test skipped: Playwright is not available");
  process.exit(0);
}

(async () => {
  const root = path.resolve(__dirname, "..");
  const pageUrl = pathToFileURL(path.join(root, "web", "index.html")).href;
  const browser = await chromium.launch({ headless: true });
  const page = await browser.newPage({ viewport: { width: 1440, height: 1000 } });
  await page.goto(pageUrl);
  await page.waitForSelector("#runButton");
  assert.strictEqual(await page.locator("h1").innerText(), "突变设计工作台");
  await page.screenshot({ path: path.join(root, "tmp", "web_app_screenshot.png"), fullPage: true });
  await browser.close();
  console.log("web UI smoke test passed");
})().catch((error) => {
  console.error(error);
  process.exit(1);
});
