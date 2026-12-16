// Page links are written for the web server (see sphinxext/pretty_urls.py), so adjust the ones it can't or doesn't write.
const adjustLink = (event) => {
  const link = event.target.closest("a[href]");
  if (!link || link.host !== window.location.host) return;
  // search results link to section/index, since Sphinx builds their URLs in the browser
  if (link.pathname.endsWith("/index"))
    link.pathname = link.pathname.slice(0, -"index".length);
  // browsers reading from disk, e.g. the zipped documentation, need the file names
  if (link.protocol !== "file:") return;
  if (link.pathname.endsWith("/")) link.pathname += "index.html";
  // API pages have dots in their names (pandas.Series.str), so list the extensions of the other files
  else if (
    !/\.(html|zip|png|jpg|svg|pdf|ipynb|json|txt|csv|xlsx)$/i.test(
      link.pathname,
    )
  )
    link.pathname += ".html";
};
document.addEventListener("click", adjustLink);
document.addEventListener("auxclick", adjustLink); // middle click
document.addEventListener("contextmenu", adjustLink); // "Open link in new tab"
// the search box is a form rather than a link
document.addEventListener("submit", ({ target }) => {
  const action = new URL(target.action);
  if (action.protocol !== "file:" || !action.pathname.endsWith("/search"))
    return;
  action.pathname += ".html";
  target.action = action.href;
});
