// Page links have no .html extension (see html_link_suffix in conf.py), which web servers like GitHub Pages resolve but browsers reading from disk don't, e.g. with the zipped documentation. Add it back there.
if (window.location.protocol === "file:") {
  const addExtension = (event) => {
    const link = event.target.closest("a[href]");
    if (!link || link.protocol !== "file:") return;
    // API pages have dots in their names (pandas.Series.str), so list the extensions of the other files
    if (
      /(\/|\.(html|zip|png|jpg|svg|pdf|ipynb|json|txt|csv|xlsx))$/i.test(
        link.pathname,
      )
    )
      return;
    link.pathname += ".html";
  };
  document.addEventListener("click", addExtension);
  document.addEventListener("auxclick", addExtension); // middle click
}
