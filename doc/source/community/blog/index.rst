Blog
====

{% for post in blog.posts %}

.. raw:: html

   <div class="card">
       <div class="card-body">
           <h5 class="card-title"><a href="{% if not post.link.startswith("http") %}{{ base_url }}{% endif %}{{ post.link }}" target="_blank">{{ post.title }}</a></h5>
           <h6 class="card-subtitle text-muted small mb-4">Source: {{ post.feed }} | Author: {{ post.author }} | Published: {{ post.published.strftime("%b %d, %Y") }}</h6>
           <div class="card-text mb-2">{{ post.summary | indent(3, blank=True) }}</div>
           <a class="card-link small" href="{% if not post.link.startswith("http") %}{{ base_url }}{% endif %}{{ post.link }}" target="_blank">Read more</a>
       </div>
   </div>

{% endfor %}

.. toctree::
   :hidden:
   :glob:

   *
