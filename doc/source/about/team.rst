Team
====

Contributors
------------

*pandas* is made with love by more than `2,000 volunteer contributors <https://github.com/pandas-dev/pandas/graphs/contributors>`__.

If you want to support pandas development, you can find information on the `donate page <https://opencollective.com/pandas>`__.

Active maintainers
------------------

.. raw:: html

   <div class="card-group maintainers">
       {% for username in maintainers.active %}
           {% set person = maintainers.github_info.get(username) %}
           <div class="card">
               <img class="card-img-top" alt="" src="{{ person.avatar_url }}"/>
               <div class="card-body">
                   <h6 class="card-title">
                       {% if person.blog %}
                           <a href="{{ person.blog }}">
                               {{ person.name or person.login }}
                           </a>
                       {% else %}
                           {{ person.name or person.login }}
                       {% endif %}
                   </h6>
                   <p class="card-text small"><a href="{{ person.html_url }}">{{ person.login }}</a></p>
               </div>
           </div>
       {% endfor %}
   </div>

Maintainers of ``pandas-stubs``
-------------------------------

.. raw:: html

   <div class="card-group maintainers">
       {% for username in maintainers.pandasstubs %}
           {% set person = maintainers.github_info.get(username) %}
           <div class="card">
               <img class="card-img-top" alt="" src="{{ person.avatar_url }}"/>
               <div class="card-body">
                   <h6 class="card-title">
                       {% if person.blog %}
                           <a href="{{ person.blog }}">
                               {{ person.name or person.login }}
                           </a>
                       {% else %}
                           {{ person.name or person.login }}
                       {% endif %}
                   </h6>
                   <p class="card-text small"><a href="{{ person.html_url }}">{{ person.login }}</a></p>
               </div>
           </div>
       {% endfor %}
   </div>

Diversity and Inclusion
-----------------------

   *pandas* expressly welcomes and encourages contributions from anyone who faces under-representation, discrimination in the technology industry
   or anyone willing to increase the diversity of our team.
   We have identified visible gaps and obstacles in sustaining diversity and inclusion in the open-source communities and we are proactive in increasing
   the diversity of our team.
   We have a :doc:`code of conduct </community/coc>` to ensure a friendly and welcoming environment.
   Please send an email to `pandas-code-of-conduct-committee <mailto:coc@pandas.pydata.org>`__, if you think we can do a
   better job at achieving this goal.

Governance
----------

The project governance is available in the :doc:`project governance page </about/governance>`.

.. _community.team.workgroups:

Workgroups
----------

{% for k, workgroup in workgroups.items() %}

{{ workgroup.name }}
{{ '~' * workgroup.name|length }}

.. raw:: html

   <ul>
       <li><b>Contact:</b>
           <a id="{{ workgroup.name|replace(' ', '-') }}" href="mailto:asp.{{ workgroup.contact }}">asp.{{ workgroup.contact }}</a>
           <script TYPE="text/javascript">
               var mail_tag_id = '{{ workgroup.name|replace(' ', '-') }}';
               var mail_tag_element = document.getElementById( mail_tag_id );
               mail_tag_element.innerHTML = mail_tag_element.innerHTML.replace(/^asp./, "");
               mail_tag_element.setAttribute('href', "mailto:"+mail_tag_element.innerHTML);
           </script>
       </li>
       <li><b>Responsibilities:</b> {{ workgroup.responsibilities }}</li>
       <li><b>Members:</b>
           <ul>
               {% for person in workgroup.members %}
                   <li>{{ person }}{% if loop.first %} (lead){% endif %}</li>
               {% endfor %}
           </ul>
       </li>
   </ul>

{% endfor %}

Inactive maintainers
--------------------

.. raw:: html

   <ul>
       {% for username in maintainers.inactive %}
           {% set person = maintainers.github_info.get(username) %}
           <li>
               <a href="{{ person.blog or person.html_url }}">
                   {{ person.name or person.login }}
               </a>
           </li>
       {% endfor %}
   </ul>
